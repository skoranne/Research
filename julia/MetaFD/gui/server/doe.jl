# Design of experiments and optimisation of the current structure with the in-process RCWA evaluator (threaded).
#
#   POST /api/doe/start    {structure, params: [{name, lo, hi, levels?}], design: grid|lhs|halton|ofat|nelder_mead|es,
#                           n?, evaluator: {mode: fixed|peak|tuned, window_nm?, lambda_target?, tol_nm?, tolerance_dnm?},
#                           objective: {key, sense}, iters?}                            -> {id}
#   GET  /api/doe/status?id=..&since=k   -> {state, done, total, rows (from k), best, log}
#   POST /api/doe/cancel   {id}
#   GET  /api/doe/validate               -> evaluator vs results/ln_design (film 0.3, recommended dimer at Qm = 2e3 and lossless)
#
# Evaluator modes (per design point):
#   fixed  η/I at the source λ (all channels), R, T
#   peak   adaptive spectrum of η (all channels) in λt ± window: λ_res, η_peak, FWHM, Q (= refined_spectrum of 81_ln_design.jl)
#   tuned  first the period is tuned by secant so the top/normal SHG peak sits at λt (as tune_period), then `peak`
# Metrics per point: eta (cm²/W), Q, fwhm_nm, lam_res_um, lam_err_nm, pair_rate (= K η_top,0, K = c 1e-16/λF⁴, the exact
# SHG<->SPDC reciprocity constant of results/ln_design/joint.txt; pairs/s/sr/nm/mW for y-pol, degenerate, normal, into air),
# R, T and optionally tol (min over ±δ width / thickness perturbations of η(λ_res,nominal) / η_nominal).

const DOE_RUNS = Dict{String,Any}()
const DOE_LOCK = ReentrantLock()

const DOE_PARAMS = ["period", "period_y", "alpha", "fill", "thickness", "etch", "w", "d", "lambda", "theta", "loss_Q"]

"SHG <-> SPDC reciprocity constant K (pairs/s/nm/sr/mW per cm²/W) at FF wavelength λF (µm)."
k_pair(λF) = 299_792_458.0 * 1e-16 / (λF * 1e-6)^4

"η (all channels), η top order 0, R, T at λ for a model."
function eval_point(m, λ; only0 = false)
    S, o = m.S, m.o
    sp = SP.pump_solution(S, o, λ, m.side, m.pol; θ = m.θ, φ = m.φ)
    η, ch = SR.shg_eff(S, o, λ, m.χ; M = m.M, side_in = m.side, pol = m.pol, θ = m.θ, φ = m.φ, sp = sp,
                       only0 = only0, sides = only0 ? (:top,) : (:top, :bottom))
    η0 = sum((c.ηI for c in ch if c.side === :top && c.Gx == 0 && c.Gy == 0); init = 0.0)
    R, T, _, _ = only0 ? (NaN, NaN, nothing, nothing) : SR.order_flux(sp)
    (η, η0, R, T)
end

"Serial adaptive peak search (each design point runs on its own thread)."
function peak_serial(fr, a, b; nc = 41, nf = 25, levels = 7)
    λ = collect(range(a, b, length = nc)); v = [fr(x) for x in λ]
    w = 2 * (λ[2] - λ[1])
    for _ in 1:levels
        r = [x[1] for x in v]; c = λ[argmax(r)]
        λf = collect(range(max(a, c - w), min(b, c + w), length = nf)); vf = [fr(x) for x in λf]
        λ = vcat(λ, λf); v = vcat(v, vf); p = sortperm(λ); λ = λ[p]; v = v[p]
        r = [x[1] for x in v]; st = 2w / (nf - 1); fw = fwhm_nm(λ, r) * 1e-3
        fw >= 8st && break
        w = max(2fw, 3st)
    end
    λ, v
end

function line_metrics(m, λt, win)
    λ, v = peak_serial(x -> eval_point(m, x), λt - win, λt + win)
    η = [x[1] for x in v]; i = argmax(η); fw = fwhm_nm(λ, η)
    edge = i == 1 || i == length(λ)
    Q = edge || fw <= 0 ? NaN : λ[i] / (fw * 1e-3 / sqrt(sqrt(2) - 1))
    (λres = λ[i], η = η[i], η0 = v[i][2], R = v[i][3], T = v[i][4], fwhm = fw, Q = Q, edge = edge)
end

"Secant on the period so the top/normal SHG peak sits at λt (tune_period of scripts/81_ln_design.jl)."
function tune_period_doc(s, λt, win; tol = 0.02, maxit = 10)
    function pk(Λ)
        s2 = deepcopy(s); SR.set_param!(s2, "period", Λ); m = SR.rcwa_model(s2)
        λ, v = peak_serial(x -> eval_point(m, x; only0 = true), λt - win, λt + win; nc = 31, nf = 21)
        r = [x[1] for x in v]; λ[argmax(r)], fwhm_nm(λ, r)
    end
    Λa = SR.get_param(s, "period"); la, _ = pk(Λa)
    Λb = Λa * (1 + 0.005 * sign(λt - la + eps())); lb, fb = pk(Λb)
    for _ in 1:maxit
        abs(lb - λt) * 1e3 < tol * max(fb, 0.01) && break
        lb == la && break
        Λc = clamp(Λb + (λt - lb) * (Λb - Λa) / (lb - la), 0.7Λa, 1.4Λa)
        Λa, la = Λb, lb
        Λb = Λc; lb, fb = pk(Λb)
    end
    Λb
end

"Evaluate one design (structure document already carrying the parameter values)."
function evaluate_design(s, ev)
    mode = get(ev, "mode", "peak")
    λt = Float64(something(get(ev, "lambda_target", nothing), s["source"]["lambda_um"]))
    win = Float64(get(ev, "window_nm", 15.0)) * 1e-3
    out = Dict{String,Any}()
    if mode == "tuned"
        Λ = tune_period_doc(s, λt, win)
        SR.set_param!(s, "period", Λ); out["period_tuned"] = Λ
    end
    m = SR.rcwa_model(s)
    if mode == "fixed"
        η, η0, R, T = eval_point(m, Float64(s["source"]["lambda_um"]))
        merge!(out, Dict("eta" => η, "eta0" => η0, "R" => R, "T" => T, "lam_res_um" => s["source"]["lambda_um"]))
        λres = Float64(s["source"]["lambda_um"])
    else
        r = line_metrics(m, λt, win)
        merge!(out, Dict("eta" => r.η, "eta0" => r.η0, "R" => r.R, "T" => r.T, "fwhm_nm" => r.fwhm, "Q" => r.Q,
                         "lam_res_um" => r.λres, "lam_err_nm" => abs(r.λres - λt) * 1e3, "peak_at_edge" => r.edge))
        λres = r.λres
    end
    out["pair_rate"] = k_pair(λres) * out["eta0"]
    δ = Float64(get(ev, "tolerance_dnm", 0.0)) * 1e-3
    if δ > 0
        ηn = out["eta"]; worst = 1.0
        for (p, sgn) in (("w_or_fill", 1), ("w_or_fill", -1), ("thickness", 1), ("thickness", -1))
            s2 = deepcopy(s)
            if p == "thickness"
                SR.set_param!(s2, "thickness", SR.get_param(s2, "thickness") + sgn * δ)
            else
                pt = string(s2["pattern"]["type"])
                if pt in ("grating", "dimer_grating")
                    Λ = SR.get_param(s2, "period"); SR.set_param!(s2, "fill", SR.get_param(s2, "fill") + sgn * 2δ / Λ)
                elseif pt in ("pillar_array", "nanodisk_array", "metalens")
                    SR.set_param!(s2, "w", SR.get_param(s2, "w") + sgn * 2δ)
                    haskey(s2["pattern"], "d_um") && SR.set_param!(s2, "d", SR.get_param(s2, "d") + sgn * 2δ)
                else
                    continue
                end
            end
            η2 = eval_point(SR.rcwa_model(s2), λres)[1]
            worst = min(worst, ηn > 0 ? η2 / ηn : 0.0)
        end
        out["tol"] = worst
    end
    out
end

# ---------------------------------------------------------------- designs (unit cube)
function halton(i, b)
    f = 1.0; r = 0.0
    while i > 0
        f /= b; r += f * (i % b); i ÷= b
    end
    r
end
const PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29]
function design_points(kind, d, n, levels; rng = Random.MersenneTwister(1))
    if kind == "grid"
        L = [max(2, l) for l in levels]
        return [[(I[k] - 1) / (L[k] - 1) for k in 1:d] for I in vec(collect(CartesianIndices(Tuple(L))))]
    elseif kind == "lhs"
        perms = [Random.randperm(rng, n) for _ in 1:d]
        return [[(perms[k][i] - rand(rng)) / n for k in 1:d] for i in 1:n]
    elseif kind == "halton"
        return [[halton(i + 20, PRIMES[k]) for k in 1:d] for i in 1:n]   # skip the first terms (correlated start)
    elseif kind == "ofat"
        pts = [fill(0.5, d)]
        for k in 1:d, l in 1:max(2, levels[k])
            u = (l - 1) / (max(2, levels[k]) - 1); abs(u - 0.5) < 1e-12 && continue
            p = fill(0.5, d); p[k] = u; push!(pts, p)
        end
        return pts
    end
    throw(ApiError(400, "unknown design $(kind)"))
end

# ---------------------------------------------------------------- run management
function doe_apply(base, params, u)
    s = deepcopy(base)
    vals = Dict{String,Any}()
    for (k, p) in enumerate(params)
        v = p["lo"] + clamp(u[k], 0.0, 1.0) * (p["hi"] - p["lo"])
        SR.set_param!(s, p["name"], v); vals[p["name"]] = v
    end
    s, vals
end

function score(row, obj)
    haskey(row, "error") && return -Inf
    k = obj["key"]; v = get(row, k, NaN)
    v isa Number || return -Inf
    isfinite(v) || return -Inf
    lg = k in ("eta", "eta0", "pair_rate", "Q")
    x = lg ? log10(max(v, 1e-300)) : v
    sc = obj["sense"] == "min" ? -x : x
    pen = get(obj, "tol_nm", nothing)
    if pen !== nothing && haskey(row, "lam_err_nm") && row["lam_err_nm"] > pen
        sc -= 2 * (row["lam_err_nm"] / pen - 1)       # soft constraint: resonance within tol of the target
    end
    sc
end

function run_eval!(R, base, params, us, ev)
    i0 = lock(() -> length(R["rows"]), DOE_LOCK)       # rows are numbered by sample index, not completion order
    rows = tmap(collect(enumerate(us))) do (k, u)
        R["cancel"] && return nothing
        s, vals = doe_apply(base, params, u)
        t0 = time()
        row = try
            merge(vals, physics(() -> evaluate_design(s, ev)))
        catch e
            merge(vals, Dict{String,Any}("error" => first(sprint(showerror, e), 300)))
        end
        row["t_s"] = time() - t0
        row["u"] = u
        lock(DOE_LOCK) do
            row["i"] = i0 + k
            row["done_order"] = length(R["rows"]) + 1
            row["score"] = score(row, R["objective"])
            push!(R["rows"], row); R["done"] += 1
        end
        row
    end
    [r for r in rows if r !== nothing]
end

"""nelder_mead_max(F, d; iters, x0, step, tol, stop, log) -> (x, f): Nelder–Mead maximisation in the unit cube [0,1]^d
(points clamped). F(points::Vector{Vector}) -> scores, so the simplex shrink is evaluated as one parallel batch."""
function nelder_mead_max(F, d; iters = 50, x0 = fill(0.5, d), step = 0.25, tol = 1e-3, stop = () -> false, log = (it, f) -> nothing)
    X = [copy(x0)]; for k in 1:d; x = copy(x0); x[k] = x[k] + step <= 1 ? x[k] + step : x[k] - step; push!(X, x); end
    Fv = F(X)
    for it in 1:iters
        stop() && break
        p = sortperm(Fv; rev = true); X = X[p]; Fv = Fv[p]
        log(it, Fv[1])
        c = sum(X[1:d]) ./ d
        xr = clamp.(c .+ (c .- X[end]), 0, 1); fr = F([xr])[1]
        if fr > Fv[1]
            xe = clamp.(c .+ 2 .* (c .- X[end]), 0, 1); fe = F([xe])[1]
            fe > fr ? (X[end] = xe; Fv[end] = fe) : (X[end] = xr; Fv[end] = fr)
        elseif fr > Fv[end-1]
            X[end] = xr; Fv[end] = fr
        else
            xc = clamp.(c .+ 0.5 .* (X[end] .- c), 0, 1); fc = F([xc])[1]
            if fc > Fv[end]
                X[end] = xc; Fv[end] = fc
            else
                X = [X[1]; [X[1] .+ 0.5 .* (x .- X[1]) for x in X[2:end]]]
                Fv = [Fv[1]; F(X[2:end])]
            end
        end
        maximum(norm(x .- X[1]) for x in X) < tol && break
    end
    i = argmax(Fv); X[i], Fv[i]
end

"""es_max(F, d; iters, λo, σ0, seed, stop, log) -> (x, f): (1+λ)-ES with the 1/5 success rule in [0,1]^d; the λ offspring
of a generation are one batch F(points)."""
function es_max(F, d; iters = 30, λo = 8, σ0 = 0.2, seed = 7, x0 = fill(0.5, d), stop = () -> false, log = (it, f, σ) -> nothing)
    rng = Random.MersenneTwister(seed)
    x = copy(x0); fx = F([x])[1]; σ = σ0
    for it in 1:iters
        stop() && break
        kids = [clamp.(x .+ σ .* randn(rng, d), 0, 1) for _ in 1:λo]
        sc = F(kids); j = argmax(sc)
        succ = count(>(fx), sc) / λo
        sc[j] > fx && (x = kids[j]; fx = sc[j])
        σ = clamp(σ * exp((succ - 0.2) / 0.8), 0.002, 0.5)
        log(it, fx, σ)
    end
    x, fx
end

"Batch objective for the optimisers: evaluate the points as DOE rows (recorded in R) and return their scores."
batch_scores(R, base, params, ev) = us -> (rows = run_eval!(R, base, params, us, ev); length(rows) == length(us) ? [r["score"] for r in rows] : fill(-Inf, length(us)))
nelder_mead!(R, base, params, ev, iters) = nelder_mead_max(batch_scores(R, base, params, ev), length(params); iters,
    stop = () -> R["cancel"], log = (it, f) -> (R["log"] = "Nelder–Mead iteration $(it): best score $(round(f, sigdigits = 5))"))
es!(R, base, params, ev, iters, λo) = es_max(batch_scores(R, base, params, ev), length(params); iters, λo,
    stop = () -> R["cancel"], log = (it, f, σ) -> (R["log"] = "(1+$(λo))-ES generation $(it): best score $(round(f, sigdigits = 5)), σ = $(round(σ, sigdigits = 3))"))

"""Indices of the non-dominated rows for objectives (ka, kb), both maximised (rows lacking a finite positive value skipped)."""
function pareto_front(rows, ka, kb)
    ok = [i for (i, r) in enumerate(rows) if get(r, ka, nothing) isa Real && get(r, kb, nothing) isa Real && isfinite(r[ka]) && isfinite(r[kb])]
    dom(j, i) = rows[j][ka] >= rows[i][ka] && rows[j][kb] >= rows[i][kb] && (rows[j][ka] > rows[i][ka] || rows[j][kb] > rows[i][kb])
    [i for i in ok if !any(j -> j != i && dom(j, i), ok)]
end

const DOE_DESIGNS = ("grid", "lhs", "halton", "ofat", "nelder_mead", "es")
"Does design parameter `n` exist for the structure's pattern type?"
function param_applies(s, n)
    t = string(get(s["pattern"], "type", "none")); d = SR.pattern_dim(t)
    n == "alpha" ? t == "dimer_grating" :
    n == "fill" ? t in ("grating", "dimer_grating") :
    n in ("w", "d") ? t in ("pillar_array", "nanodisk_array", "metalens") :
    n == "period" || n == "etch" ? d > 0 :
    n == "period_y" ? d == 2 : true
end
"Second Pareto objective (with eta, both maximised): tolerance if computed, else line width, else FF transmission."
pareto_key(rs) = any(r -> haskey(r, "tol"), rs) ? "tol" : any(r -> haskey(r, "fwhm_nm"), rs) ? "fwhm_nm" : "T"

function doe_start(b)
    base = as_structure(b)
    ps = get(b, "params", Any[])
    (ps isa AbstractVector && !isempty(ps)) || throw(ApiError(400, "choose at least one parameter"))
    length(ps) <= 10 || throw(ApiError(400, "at most 10 parameters"))
    params = Any[]
    for p in ps
        p isa AbstractDict || throw(ApiError(400, "each parameter must be {name, lo, hi}"))
        n = string(get(p, "name", "")); n in DOE_PARAMS || throw(ApiError(400, "unknown parameter $(n) (known: $(join(DOE_PARAMS, ", ")))"))
        lo = getnum(p, "lo", NaN); hi = getnum(p, "hi", NaN); hi >= lo || throw(ApiError(400, "$(n): need lo <= hi"))
        getint(p, "levels", 3; lo = 1, hi = 50)
        (isfinite(lo) && isfinite(hi)) || throw(ApiError(400, "$(n): range must be finite"))
        param_applies(base, n) || throw(ApiError(400, "parameter $(n) does not apply to a $(get(base["pattern"], "type", "none")) structure"))
        try SR.get_param(base, n) catch; throw(ApiError(400, "parameter $(n) does not apply to this structure")) end
        for v in (lo, hi)                       # both ends of every range must give a valid structure
            s2 = deepcopy(base); SR.set_param!(s2, n, v)
            try validate_structure!(s2) catch e
                e isa ApiError && throw(ApiError(400, "$(n) = $(v): " * e.msg)); rethrow()
            end
        end
        push!(params, Dict("name" => n, "lo" => lo, "hi" => hi, "levels" => round(Int, get(p, "levels", 3))))
    end
    kind = getstr(b, "design", "lhs")
    kind in DOE_DESIGNS || throw(ApiError(400, "design must be one of $(join(DOE_DESIGNS, ", "))"))
    n = getint(b, "n", 16; lo = 1, hi = 2000)
    ev = get(b, "evaluator", Dict{String,Any}("mode" => "peak"))
    obj = get(b, "objective", Dict{String,Any}("key" => "eta", "sense" => "max"))
    iters = getint(b, "iters", 20; lo = 1, hi = 500)
    us = kind in ("grid", "lhs", "halton", "ofat") ? design_points(kind, length(params), n, [p["levels"] for p in params]) : nothing
    us !== nothing && length(us) > 500 && throw(ApiError(400, "$(length(us)) design points: limit 500 per study"))
    ev isa AbstractDict || throw(ApiError(400, "evaluator must be an object"))
    string(get(ev, "mode", "peak")) in ("fixed", "peak", "tuned") || throw(ApiError(400, "evaluator.mode must be fixed, peak or tuned"))
    getnum(ev, "window_nm", 15.0; lo = 0.01, hi = 500); getnum(ev, "tolerance_dnm", 0.0; lo = 0, hi = 100)
    get(ev, "lambda_target", nothing) === nothing || getnum(ev, "lambda_target", 1.0; lo = 0.05, hi = 100)
    obj isa AbstractDict && string(get(obj, "key", "")) in ("eta", "eta0", "Q", "fwhm_nm", "lam_err_nm", "pair_rate", "tol", "R", "T") &&
        string(get(obj, "sense", "max")) in ("max", "min") || throw(ApiError(400, "objective must be {key: eta|Q|fwhm_nm|lam_err_nm|pair_rate|tol|R|T, sense: max|min}"))
    checked_model(base)
    id = bytes2hex(rand(UInt8, 5))
    R = Dict{String,Any}("id" => id, "state" => "running", "done" => 0, "total" => us === nothing ? 0 : length(us), "rows" => Any[],
                         "params" => params, "design" => kind, "evaluator" => ev, "objective" => obj, "cancel" => false,
                         "log" => "", "started" => time(), "base" => base)
    lock(() -> (DOE_RUNS[id] = R), DOE_LOCK)
    Threads.@spawn try
        if us !== nothing
            run_eval!(R, base, params, us, ev)
        elseif kind == "nelder_mead"
            R["total"] = -1; nelder_mead!(R, base, params, ev, iters)
        elseif kind == "es"
            R["total"] = -1; es!(R, base, params, ev, iters, getint(b, "lambda", 8; lo = 2, hi = 64))
        end
        R["state"] = R["cancel"] ? "cancelled" : "done"
    catch e
        R["state"] = "failed"; R["log"] = sprint(showerror, e)
        @error "DOE run failed" exception = (e, catch_backtrace())
    finally
        R["elapsed"] = time() - R["started"]
    end
    Dict("id" => id, "total" => R["total"])
end

function doe_status(q)
    R = get(DOE_RUNS, get(q, "id", ""), nothing)
    R === nothing && throw(ApiError(404, "no DOE run $(get(q, "id", ""))"))
    k = something(tryparse(Int, get(q, "since", "0")), 0)
    # One consistent snapshot: state / done are read under the same lock as the rows. Reading them later (after the
    # slow best-structure step) could report "done" with rows from before the last points finished, and a client that
    # stops polling at "done" would then miss rows (found by t_doe when the first status call was still compiling).
    rows, best, state, done, total = lock(DOE_LOCK) do
        rs = R["rows"]
        st0, d0, t0 = R["state"], R["done"], R["total"]
        b = isempty(rs) ? nothing : rs[argmax([r["score"] for r in rs])]
        [Dict(kk => vv for (kk, vv) in r if kk != "u") for r in rs[k+1:end]], b, st0, d0, t0
    end
    bestd = best === nothing ? nothing : Dict(kk => vv for (kk, vv) in best if kk != "u")
    bs = nothing
    if best !== nothing && !haskey(best, "error")
        bs, _ = doe_apply(R["base"], R["params"], best["u"])
        haskey(best, "period_tuned") && SR.set_param!(bs, "period", best["period_tuned"])
    end
    pf = lock(DOE_LOCK) do
        rs = [r for r in R["rows"] if !haskey(r, "error")]
        [rs[i]["i"] for i in pareto_front(rs, "eta", pareto_key(rs))]
    end
    pk = lock(() -> pareto_key([r for r in R["rows"] if !haskey(r, "error")]), DOE_LOCK)
    Dict("id" => R["id"], "state" => state, "done" => done, "total" => total, "rows" => rows, "best" => bestd, "pareto" => pf, "pareto_keys" => ["eta", pk], "design" => R["design"],
         "best_structure" => bs, "log" => R["log"], "params" => R["params"], "objective" => R["objective"],
         "elapsed" => get(R, "elapsed", time() - R["started"]))
end

route!("POST", "/api/doe/start", (q, b) -> doe_start(b))
route!("GET", "/api/doe/status", doe_status)
route!("POST", "/api/doe/cancel", function (q, b)
    R = get(DOE_RUNS, getstr(b, "id", ""), nothing); R === nothing && throw(ApiError(404, "no such run"))
    R["cancel"] = true; Dict("cancelled" => R["id"])
end)

# ---------------------------------------------------------------- validation against results/ln_design/summary.txt
const DOE_VALID = Ref{Any}(nothing)
function doe_validate()
    t0 = time()
    rec = JSON.parse(JSON.json(DEFAULT_STRUCTURE))
    rec["loss_Q"] = 2000
    film = SR.film_twin(rec); film["loss_Q"] = nothing
    ηfilm = eval_point(SR.rcwa_model(film), 1.55)[1]
    r2e3 = line_metrics(SR.rcwa_model(rec), 1.55, 0.01)
    rl = deepcopy(rec); rl["loss_Q"] = nothing
    rinf = line_metrics(SR.rcwa_model(rl), 1.55, 0.004)
    rows = [Dict("case" => "film t = 0.3 µm on SiO2 (λ = 1.55)", "ref" => 4.6249e-16, "got" => ηfilm),
            Dict("case" => "dimer α=0.15 Λ=0.91659, Qm = 2e3, peak η/I", "ref" => 1.104e-10, "got" => r2e3.η),
            Dict("case" => "dimer α=0.15 Λ=0.91659, lossless, peak η/I", "ref" => 1.489e-9, "got" => rinf.η),
            Dict("case" => "dimer lossless: λ_res (µm)", "ref" => 1.54998, "got" => rinf.λres),
            Dict("case" => "dimer lossless: Q", "ref" => 2260.0, "got" => rinf.Q)]
    for r in rows; r["ratio"] = r["got"] / r["ref"]; end
    Dict("rows" => rows, "timing_s" => time() - t0,
         "source" => "results/ln_design/summary.txt (shg_design.txt: film 4.6249e-16; α=0.150 Λ=0.91659 Q=2.26e3, lossless 1.489e-09, Qm=2e3 1.104e-10 cm²/W)")
end
route!("GET", "/api/doe/validate", function (q)
    run = get(q, "run", "") == "1"
    if DOE_VALID[] === nothing || (run && get(q, "force", "") == "1")
        run || throw(ApiError(409, "validation not run yet in this server: call with run=1 (~30 s)"))
        DOE_VALID[] = physics(doe_validate)
    end
    DOE_VALID[]
end)
