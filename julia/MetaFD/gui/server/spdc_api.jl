# SPDC & squeezed light page: routes /api/spdc/*.
#   POST /api/spdc/spectrum  {structure, M?, lambda_p?, lo, hi, n}   normal-direction pair-rate density vs signal λ (refined
#                                                                    around the line), FWHM, Q, ∫dλ, η_SHG,0/I via reciprocity
#   POST /api/spdc/map       {structure, M?, lambda_p?, lo, hi, nl, smax, ns, axis}   rate density (λs × sinθ) map
#   POST /api/spdc/jsa       {structure, M?, lambda_p?, span_nm, n, pump_fwhm_nm}     |JSA|, Schmidt number K
#   POST /api/spdc/squeeze   {eta_I, lambda_F, I_W_cm2 | P_W + w_um, eta_det, Q, ...}   degenerate squeezing, pump for 1/3/10 dB,
#                                                                    thermal / damage / bandwidth limits
#   POST /api/spdc/qei       {r, lambda_um, V_um3, two_mode, lambda_s, lambda_i}       vacuum-subtracted <:T00:> of the emitted
#                                                                    squeezed state and the Ford-Roman / Fewster QEI check
#   GET  /api/spdc/reference                                          reference numbers (results/ln_design, results/ln_phonon)
# Physics: src/spdc.jl (quantum-classical correspondence, reverse fields, overlap γ).  The structure document is converted
# by StructureRCWA.rcwa_model (jobs/lib/structure_rcwa.jl, loaded by server/design.jl) when available, else by sp_fallback_model.

const SP_POLY = (0.0im, 1.0 + 0im, 0.0im)
const SP_CACHE = Dict{String,Any}()
const SP_LOCK = ReentrantLock()
const SP_KREF = 299_792_458.0 * 1e-16          # K = c 1e-16 / λF^4 (λF in m): pairs/s/nm/sr/mW per (cm²/W)
const SP_BEST = Dict("lambda_um" => 1.55, "peak_density" => 1.8645e7, "int_dl_normal" => 3.8571e6, "pairs_NA03" => 3.6017e3,
                     "eta0_I" => 3.58983e-9, "Q" => 5650, "alpha" => 0.10, "Lambda" => 0.9124561076800916,
                     "source" => "results/ln_design/spdc_map.txt, joint.txt (M = 20, d33 = 25.2 pm/V)")

sp_key(x...) = bytes2hex(sha1(JSON.json(Any[x...])))
function sp_cached(f, key)
    v = lock(() -> get(SP_CACHE, key, nothing), SP_LOCK)
    v !== nothing && return v
    v = f()
    lock(SP_LOCK) do
        length(SP_CACHE) > 24 && empty!(SP_CACHE)
        SP_CACHE[key] = v
    end
    v
end
function sp_tmap(f, xs)
    v = collect(xs); out = Vector{Any}(undef, length(v))     # BLAS threads = 1 is set once at load (design.jl)
    Threads.@threads :dynamic for i in eachindex(v); out[i] = f(v[i]); end
    out
end
"Structure of a request body: the key is required (null = the default structure); it must have a non-empty layer list."
function sp_req_structure(b)
    (b isa AbstractDict && haskey(b, "structure")) || throw(ApiError(400, "request needs \"structure\" (null = the default structure)"))
    s = b["structure"]; s === nothing && return deepcopy(DEFAULT_STRUCTURE)
    (s isa AbstractDict && get(s, "layers", nothing) isa AbstractVector && !isempty(s["layers"])) || throw(ApiError(400, "structure has no layers"))
    s
end
"Run f; errors caused by malformed input (missing keys, wrong types) become 400 instead of 500."
function sp_guard(f, what)
    try
        f()
    catch e
        (e isa ApiError || e isa InterruptException || e isa OutOfMemoryError || e isa StackOverflowError) && rethrow()
        throw(ApiError(400, "$(what) not understood: " * first(sprint(showerror, e), 300)))
    end
end

"Minimal converter (film / grating / dimer, LN X-cut + SiO2 + air) used only if StructureRCWA is unavailable."
function sp_fallback_model(s; M = nothing)
    mat(m) = (n = lowercase(string(m)); n in ("air", "vacuum") ? SP.eps_air : n in ("sio2",) ? SP.eps_sio2 :
              n in ("linbo3", "ln") ? SP.eps_ln_xcut : throw(ApiError(400, "fallback converter knows air, SiO2, LiNbO3 only (got $(m))")))
    p = get(s, "pattern", Dict()); t = string(get(p, "type", "none"))
    P = get(p, "period_um", [1.0]); Λ = Float64(P isa AbstractVector ? P[1] : P)
    sup = mat(get(s, "superstrate", "air")); sub = mat(get(s, "substrate", "SiO2"))
    layers = SP.Layer[]
    for L in get(s, "layers", Any[])
        th = Float64(L["thickness_um"]); f = mat(L["material"]); nl = f === SP.eps_ln_xcut
        if get(L, "patterned", false) && t in ("grating", "dimer_grating")
            e = Float64(get(p, "etch_um", th)); fill = Float64(get(p, "fill", 0.7)); α = Float64(get(p, "alpha", 0.0))
            bl = t == "grating" ? [SP.Block(Λ / 2 - fill * Λ / 2, Λ / 2 + fill * Λ / 2, 0.0, 1.0, f, nl)] :
                 [SP.Block(Λ / 4 - fill * Λ / 4, Λ / 4 + fill * Λ / 4, 0.0, 1.0, f, nl),
                  SP.Block(3Λ / 4 - fill * (1 - α) * Λ / 4, 3Λ / 4 + fill * (1 - α) * Λ / 4, 0.0, 1.0, f, nl)]
            push!(layers, SP.Layer(e, sup, false, bl)); th - e > 1e-9 && push!(layers, SP.Layer(th - e, f, nl))
        else
            push!(layers, SP.Layer(th, f, nl))
        end
    end
    S = SP.Structure(Λ, 1.0, 1, sup, sub, layers)
    Mv = M === nothing ? 15 : M
    unpat = all(L -> isempty(L.blocks), layers); unpat && (Mv = 0)
    (S = S, o = RC.orders_1d(Mv), M = Mv, dim = 1, χ = SP.chi2_ln_lab(), λ = Float64(get(get(s, "source", Dict()), "lambda_um", 1.55)),
     notes = ["fallback converter (StructureRCWA not loaded): X-cut LN / SiO2 / air, 1D patterns only"])
end
function sp_model(s; M = nothing)
    if isdefined(Main, :StructureRCWA)
        m = Main.StructureRCWA.rcwa_model(s; M)
        return (S = m.S, o = m.o, M = m.M, dim = m.dim, χ = m.χ, λ = m.λ, notes = vcat(["converted by StructureRCWA.rcwa_model (jobs/lib/structure_rcwa.jl)"], m.notes))
    end
    sp_fallback_model(s; M)
end
sp_grid(S, M) = M == 0 ? (1, 1) : S.dim == 1 ? (max(8(2M + 1), 64), 1) : (max(4(2M + 1), 48), max(4(2M + 1), 48))

"Model + pump solution (cached by structure, M, λp)."
function sp_setup(b)
    s = sp_req_structure(b)
    Mreq = get(b, "M", nothing) === nothing ? nothing : getint(b, "M", 15; lo = 0, hi = 40)
    m = sp_guard(() -> sp_model(s; M = Mreq), "structure")
    m.dim == 2 && m.M > 6 && throw(ApiError(400, "2D cells: M ≤ 6 for interactive use"))
    λF = m.λ
    λp = getnum(b, "lambda_p", λF / 2; lo = 0.2, hi = 5.0)
    key = sp_key(s, m.M, λp)
    sp = sp_cached(() -> SP.pump_solution(m.S, m.o, λp, :top, SP_POLY), key * "pump")
    (s = s, m = m, sp = sp, λp = λp, λF = λF, key = key)
end
"Normal-direction rate density 2x2 (signal pol a, idler pol b; 1 = x, 2 = y) at signal λs (both photons into air)."
function sp_rate(st, λs; ks = (0.0, 0.0))
    λi = 1 / (1 / st.λp - 1 / λs)
    nx, ny = sp_grid(st.m.S, st.m.M)
    r, _ = SP.spdc_point(st.m.S, st.m.o, st.sp, λs, λi, :top, :top, ks, st.m.χ; nx, ny, nz = 20)
    r
end
function sp_fwhm(λ, r)
    i = argmax(r); h = r[i] / 2
    lo = i; while lo > 1 && r[lo] >= h; lo -= 1; end
    hi = i; while hi < length(r) && r[hi] >= h; hi += 1; end
    (lo == 1 || hi == length(r)) ? NaN : (λ[hi] - λ[lo]) * 1e3
end
sp_trapz(x, y) = sum((x[k+1] - x[k]) * (y[k+1] + y[k]) / 2 for k in 1:length(x)-1; init = 0.0)

function sp_spectrum(b)
    st = sp_setup(b)
    lo = getnum(b, "lo", st.λF - 0.05; lo = 0.3, hi = 5); hi = getnum(b, "hi", st.λF + 0.05; lo = lo + 1e-4, hi = 5)
    n = getint(b, "n", 41; lo = 5, hi = 401)
    f(x) = (r = sp_rate(st, x); (sum(r), r[2, 2]))
    λ = collect(range(lo, hi, length = n)); v = sp_tmap(f, λ)
    tot = [x[1] for x in v]; yy = [x[2] for x in v]
    w = 2 * (λ[2] - λ[1])
    for _ in 1:6                                   # zoom on the line until the FWHM is resolved by ≥ 8 points
        c = λ[argmax(tot)]
        λf = collect(range(max(lo, c - w), min(hi, c + w), length = 31)); vf = sp_tmap(f, λf)
        λ = vcat(λ, λf); tot = vcat(tot, [x[1] for x in vf]); yy = vcat(yy, [x[2] for x in vf])
        p = sortperm(λ); λ = λ[p]; tot = tot[p]; yy = yy[p]
        fw = sp_fwhm(λ, tot) * 1e-3
        (isnan(fw) || fw >= 8 * (2w / 30)) && break
        w = max(2fw, 3 * (2w / 30))
    end
    ipk = argmax(tot); fw = sp_fwhm(λ, tot)
    rd = sp_rate(st, 2st.λp)                      # exactly degenerate
    K = SP_KREF / (2st.λp * 1e-6)^4
    film = nothing
    if isdefined(Main, :StructureRCWA)
        try
            sf = Main.StructureRCWA.film_twin(st.s)
            fb = Dict{String,Any}("structure" => sf, "lambda_p" => st.λp)
            stf = sp_setup(fb)
            film = sum(sp_rate(stf, 2st.λp))
        catch
        end
    end
    best = abs(st.m.S.Lx - SP_BEST["Lambda"]) < 1e-4 && get(st.s, "loss_Q", nothing) === nothing   # reference is lossless
    Dict("lambda" => λ, "rate" => tot, "rate_yy" => yy, "peak_lambda" => λ[ipk], "peak" => tot[ipk], "fwhm_nm" => fw,
         # The pair-rate line at fixed pump is |L(ω_s)|²|L(ω_p − ω_s)|² ≈ Lorentzian² in the detuning when signal and
         # idler sit on the same resonance, so its FWHM is √(√2−1) = 0.6436 × the mode FWHM. Q_line = λ/FWHM of the
         # pair-rate line; Q (= Q_mode_est) converts it to the resonance Q under that Lorentzian² assumption.
         "Q_line" => isnan(fw) ? nothing : λ[ipk] * 1e3 / fw,
         "Q" => isnan(fw) ? nothing : sqrt(sqrt(2) - 1) * λ[ipk] * 1e3 / fw,
         "Q_note" => "Q = √(√2−1)·Q_line: mode Q from the pair-rate line, assuming signal and idler on one Lorentzian resonance",
         "int_dl" => sp_trapz(λ .* 1e3, tot),
         "degenerate" => Dict("lambda_s" => 2st.λp, "rate" => sum(rd), "rate_yy" => rd[2, 2], "rate_xx" => rd[1, 1],
                              "eta0_I_cm2_W" => rd[2, 2] / K, "K" => K),
         "film_degenerate" => film, "enhancement" => film === nothing ? nothing : sum(rd) / film,
         "lambda_p" => st.λp, "M" => st.m.M, "notes" => st.m.notes,
         "reference" => best ? Dict("peak_density_ref" => SP_BEST["peak_density"], "ratio" => sum(rd) / SP_BEST["peak_density"],
                                    "eta0_ref" => SP_BEST["eta0_I"], "eta_ratio" => rd[2, 2] / K / SP_BEST["eta0_I"]) : nothing,
         "units" => "pairs / (s · sr · nm · mW), signal-photon bin, both photons into the superstrate (air), normal direction")
end

function sp_map(b)
    st = sp_setup(b)
    lo = getnum(b, "lo", st.λF - 0.004; lo = 0.3, hi = 5); hi = getnum(b, "hi", st.λF + 0.004; lo = lo + 1e-5, hi = 5)
    nl = getint(b, "nl", 25; lo = 3, hi = 81); ns = getint(b, "ns", 15; lo = 2, hi = 61)
    smax = getnum(b, "smax", 0.05; lo = 1e-4, hi = 0.9); axis = getstr(b, "axis", "x")
    λs = collect(range(lo, hi, length = nl)); ss = collect(range(0, smax, length = ns))
    pts = [(i, j) for j in 1:ns for i in 1:nl]
    v = sp_tmap(pts) do (i, j)
        k = 2π / λs[i] * ss[j]
        sum(sp_rate(st, λs[i]; ks = axis == "x" ? (k, 0.0) : (0.0, k)))
    end
    D = zeros(nl, ns)
    for (k, (i, j)) in enumerate(pts); D[i, j] = v[k]; end
    prof = [sp_trapz(λs .* 1e3, D[:, j]) for j in 1:ns]
    hw = NaN
    for j in 2:ns
        if prof[j] <= prof[1] / 2
            hw = ss[j-1] + (ss[j] - ss[j-1]) * (prof[j-1] - prof[1] / 2) / (prof[j-1] - prof[j]); break
        end
    end
    Dict("lambda" => λs, "sin" => ss, "axis" => axis, "data" => vec(D), "nx" => nl, "ny" => ns, "profile_int_dl" => prof,
         "hwhm_sin" => hw, "note" => "λ grid is coarse: profile_int_dl under-resolves lines narrower than the λ step; use it for the angular shape")
end

function sp_jsa(b)
    st = sp_setup(b)
    n = getint(b, "n", 31; lo = 9, hi = 61); span = getnum(b, "span_nm", 2.0; lo = 0.01, hi = 200)
    fw = getnum(b, "pump_fwhm_nm", 0.1; lo = 0, hi = 50)
    λd = 2st.λp
    λs = collect(range(λd - span * 1e-3 / 2, λd + span * 1e-3 / 2, length = n))
    S, o = st.m.S, st.m.o
    rev = sp_tmap(λ -> SP.reverse_solution(S, o, λ, :top, 0.0, 0.0, 2)[1], λs)
    nx, ny = sp_grid(S, st.m.M)
    pairs = [(i, j) for j in 1:n for i in 1:n]
    γ = sp_tmap(pairs) do (i, j)
        SP.overlap_gamma(st.sp, rev[i], rev[j], st.m.χ; nx, ny, nz = 16)
    end
    c = 299_792_458.0
    ω(λ) = 2π * c / (λ * 1e-6)
    ωp = ω(st.λp)
    σω = fw == 0 ? 0.0 : (2π * c * fw * 1e-9 / (st.λp * 1e-6)^2) / (2sqrt(2log(2)))
    dω = abs(ω(λs[1]) - ω(λs[2]))
    F = zeros(ComplexF64, n, n)
    for (k, (i, j)) in enumerate(pairs)
        Δ = ω(λs[i]) + ω(λs[j]) - ωp
        α = fw == 0 ? (abs(Δ) <= dω / 2 ? 1.0 : 0.0) : exp(-Δ^2 / (4σω^2))   # amplitude envelope (intensity FWHM = fw)
        F[i, j] = α * γ[k] * sqrt(ω(λs[i]) * ω(λs[j]))
    end
    nrm = sqrt(sum(abs2, F))
    nrm > 0 && (F ./= nrm)
    sv = svdvals(F); λk = sv .^ 2 ./ sum(sv .^ 2)
    K = 1 / sum(λk .^ 2)
    Dict("lambda" => λs, "n" => n, "jsa" => vec(abs.(F)), "K" => K, "schmidt" => λk[1:min(10, end)], "pump_fwhm_nm" => fw,
         "cw" => fw == 0, "purity" => 1 / K,
         "notes" => ["normal emission, y-polarised signal and idler, both into air; pump field taken at the central λp (pump non-resonant)",
                     fw == 0 ? "CW pump: the JSA is a single anti-diagonal line, K is limited only by the grid (K → ∞)" : "Gaussian pump amplitude envelope α(ωs+ωi), intensity FWHM = pump_fwhm_nm"])
end

# ---------------------------------------------------------------- squeezing
const SP_THERMAL = joinpath(METAFD_ROOT, "results", "ln_phonon", "thermal_limits.csv")
function sp_thermal_table()
    isfile(SP_THERMAL) || return Any[]
    rows = Any[]
    for (k, l) in enumerate(eachline(SP_THERMAL))
        k == 1 && continue
        f = split(l, ',')
        length(f) >= 7 || continue
        push!(rows, Dict("design" => f[1] == "spdc" ? "SPDC-best dimer α=0.1 (Q 5650)" : "recommended dimer α=0.15 (Q 2260)", "key" => f[1],
                         "Q" => f[1] == "spdc" ? 5650 : 2260, "T0" => parse(Float64, f[2]), "w_um" => parse(Float64, f[3]),
                         "A" => parse(Float64, f[4]),
                         "absorption" => (A = parse(Float64, f[4]); A < 1e-3 ? "(i) intrinsic LN, A = 2Q/Q_abs" : A <= 1e-3 ? "(ii) surface/defect A = 1e-3" : "(iii) all non-radiative loss A = $(A)"),
                         "Rth_K_W" => parse(Float64, f[5]), "dTmax_K" => parse(Float64, f[6]), "Pmax_W" => parse(Float64, f[7])))
    end
    rows
end
function sp_pulse_limits()
    p = joinpath(METAFD_ROOT, "results", "ln_phonon", "thermal.txt")
    isfile(p) || return Any[]
    out = Any[]
    for l in eachline(p)
        m = match(r"T0 =\s*([\d.]+) K (recommended|SPDC-best).*?ΔT_max ([\d.]+) K → incident pulse energy limit ([\d.e+-]+) J", l)
        m === nothing && continue
        push!(out, Dict("T0" => parse(Float64, m[1]), "design" => m[2] == "SPDC-best" ? "spdc" : "rec", "dTmax_K" => parse(Float64, m[3]),
                        "E_max_J" => parse(Float64, m[4]), "w_um" => 30.0, "A" => 1e-3))
    end
    out
end

sp_dB(V) = -10log10(V)
sp_obs(r, η) = (η * exp(-2r) + 1 - η, η * exp(2r) + 1 - η)
"Squeezing parameter needed for an OBSERVED squeezing of D dB with total efficiency η (nothing if unreachable)."
function sp_r_for(D, η)
    v = 10^(-D / 10)
    x = (v - (1 - η)) / η
    x <= 1e-12 ? nothing : -log(x) / 2              # at/below the η ceiling −10 log10(1−η): unreachable
end

function sp_squeeze(b)
    ηI = getnum(b, "eta_I", SP_BEST["eta0_I"]; lo = 0, hi = 1)             # cm²/W (SHG into the squeezed mode's channel)
    λF = getnum(b, "lambda_F", 1.55; lo = 0.3, hi = 5)
    w = getnum(b, "w_um", 30.0; lo = 0.1, hi = 1e5)
    A = π * (w * 1e-4)^2                                                    # cm² (flat-top equivalent of a waist w)
    I = haskey(something(b, Dict()), "I_W_cm2") ? getnum(b, "I_W_cm2", 1e6; lo = 0, hi = 1e14) : getnum(b, "P_W", 1.0; lo = 0, hi = 1e9) / A
    η = getnum(b, "eta_det", 0.9; lo = 0, hi = 1)
    Q = getnum(b, "Q", 5650; lo = 1, hi = 1e9)
    Idam = getnum(b, "damage_GW_cm2", 1.0; lo = 1e-6, hi = 1e4) * 1e9
    τp = getnum(b, "pulse_ps", 0.0; lo = 0, hi = 1e9) * 1e-12
    r = sqrt(ηI * I)
    Vm, Vp = sp_obs(r, η)
    c = 299_792_458.0; ω = 2π * c / (λF * 1e-6)
    τph = Q / ω
    targets = Any[]
    for D in (1.0, 3.0, 10.0)
        r0 = D * log(10) / 20                              # ideal (η = 1)
        rη = sp_r_for(D, η)
        Iid = r0^2 / ηI; Iη = rη === nothing ? nothing : rη^2 / ηI
        push!(targets, Dict("dB" => D, "r_ideal" => r0, "I_ideal_W_cm2" => Iid, "P_ideal_W" => Iid * A,
                            "r_needed" => rη, "I_needed_W_cm2" => Iη, "P_needed_W" => Iη === nothing ? nothing : Iη * A,
                            "reachable" => rη !== nothing, "below_damage" => Iη !== nothing && Iη < Idam))
    end
    th = sp_thermal_table(); pl = sp_pulse_limits()
    lim = Any[]
    for t in th
        abs(t["w_um"] - w) < 1e-6 || continue
        Ith = t["Pmax_W"] / A; rt = sqrt(ηI * Ith); a, _ = sp_obs(rt, η)
        push!(lim, merge(t, Dict("I_W_cm2" => Ith, "r" => rt, "dB_ideal" => 20rt / log(10), "dB_obs" => sp_dB(a), "kind" => "CW thermal")))
    end
    plim = Any[]
    for p in pl
        tp = τp > 0 ? τp : max(3τph, 1e-12)
        Ipk = min(p["E_max_J"] / (π * (p["w_um"] * 1e-4)^2 * tp), Idam)
        rt = sqrt(ηI * Ipk); a, _ = sp_obs(rt, η)
        push!(plim, merge(p, Dict("pulse_s" => tp, "I_peak_W_cm2" => Ipk, "damage_limited" => Ipk >= Idam, "r" => rt,
                                  "dB_ideal" => 20rt / log(10), "dB_obs" => sp_dB(a))))
    end
    Is = exp10.(range(3, 11, length = 81))
    curve = [(rr = sqrt(ηI * x); (a, bb) = sp_obs(rr, η); Dict("I" => x, "r" => rr, "sq_dB" => sp_dB(a), "anti_dB" => -sp_dB(bb), "ideal_dB" => 20rr / log(10))) for x in Is]
    Dict("r" => r, "I_W_cm2" => I, "P_W" => I * A, "A_cm2" => A, "eta_I" => ηI, "eta_det" => η,
         "squeezing_ideal_dB" => 20r / log(10), "squeezing_obs_dB" => sp_dB(Vm), "antisqueezing_obs_dB" => -sp_dB(Vp),
         "V_minus" => Vm, "V_plus" => Vp, "max_obs_dB" => η < 1 ? -10log10(1 - η) : Inf,
         "photon_lifetime_s" => τph, "bandwidth_nm" => λF * 1e3 / Q, "bandwidth_Hz" => c / (λF * 1e-6) / Q, "min_pulse_s" => 3τph,
         "targets" => targets, "thermal_cw" => lim, "thermal_pulsed" => plim, "curve" => curve, "damage_W_cm2" => Idam,
         "derivation" => [
            "Undepleted coupled-mode equations with |A|² = power (W):  dA_SH/dz = -iκ A_FF²,  dA_FF/dz = -iκ* A_SH A_FF*.",
            "Manley-Rowe: d(|A_FF|² + |A_SH|²)/dz = 0 (power) and N_FF + 2 N_SH conserved (photon flux) - fixes the relative factor of the two equations.",
            "SHG (A_FF undepleted): P_SH = |κL|² P_FF²  ⇒  η = |κL|² (1/W);  for a plane-wave metasurface η = η_I / A_beam, η_I = P_SH/(P_FF I_FF) (cm²/W).",
            "Degenerate parametric amplification (A_SH = pump, undepleted): A(L) = A cosh(gL) - i e^{iφ} A* sinh(gL), g = |κ| √P_p  ⇒  r = |κ|L √P_p = √(η P_p) = √(η_I I_p).",
            "Check with the photon-number Hamiltonian H = ħg(a†²b + a²b†): η = 2g²t²/(ħω) and r = 2gt|b| = √(η P_p) (same result; conventions that write κ/2 in one equation change κ, not r(η)).",
            "η_I must be the SHG efficiency of the SAME mode pair: FF in the squeezed mode (normal, y-pol, reflected into air), SH into the time-reverse of the pump input (normal into air) = η_SHG,0/I, obtained from the computed pair density by the exact reciprocity constant K = c·1e-16/λF⁴.",
            "Quadrature variances (vacuum = 1): V∓ = η e^{∓2r} + 1 - η (η = total detection efficiency); squeezing dB = -10 log10 V-.",
            "The CW plane-wave result applies inside the resonance bandwidth λ/Q; pulses shorter than ~ the photon lifetime τ = Q/ω see a reduced enhancement."])
end

# ---------------------------------------------------------------- QEI for the emitted squeezed state
"""Normal-ordered (= Hadamard-renormalised in the flat vacuum region Ω) energy density of a squeezed state of plane-wave
mode(s) in quantisation volume V, and the EM worldline QEI with Gaussian sampling g(t) = e^{-t²/τ0²}/(√π τ0):
  single mode:  ⟨:T00:⟩(t) = (ħω/V)[sinh²r − sinh r cosh r cos(2ωt − ϕ)]
  two mode:     ⟨:T00:⟩(t) = (ħ/V)[(ωs+ωi) sinh²r − 2√(ωs ωi) sinh r cosh r cos((ωs+ωi)t − ϕ)]
  QEI:          ∫ g ⟨:T00:⟩ dt ≥ −(ħ/(8π² c³)) ∫ |(√g)''|² dt = −3ħ/(32π² c³ τ0⁴)   (Fewster-Pfenning EM bound, as VacuumQED.qei_check)."""
function sp_qei(b)
    r = getnum(b, "r", 0.5; lo = 0, hi = 10)
    λ = getnum(b, "lambda_um", 1.55; lo = 0.1, hi = 100)
    V = getnum(b, "V_um3", λ^3; lo = 1e-6, hi = 1e18) * 1e-18
    two = get(something(b, Dict()), "two_mode", false) === true
    λs = getnum(b, "lambda_s", λ; lo = 0.1, hi = 100); λi = getnum(b, "lambda_i", λ; lo = 0.1, hi = 100)
    ħ = 1.054571817e-34; c = 299_792_458.0
    ωs = 2π * c / (λs * 1e-6); ωi = 2π * c / (λi * 1e-6); ω = 2π * c / (λ * 1e-6)
    a0, a1, Ω = two ? (ħ * (ωs + ωi) / V * sinh(r)^2, ħ * 2sqrt(ωs * ωi) / V * sinh(r) * cosh(r), ωs + ωi) :
                      (ħ * ω / V * sinh(r)^2, ħ * ω / V * sinh(r) * cosh(r), 2ω)
    ρ(t) = a0 - a1 * cos(Ω * t)                          # worst phase (minimum at t = 0)
    T = 2π / Ω
    ts = collect(range(-2T, 2T, length = 401))
    τs = exp10.(range(log10(0.02 / Ω), log10(50 / Ω), length = 60))
    rows = Any[]; worst = Inf
    xs, ws = VQ.gauss(400, -6.0, 6.0)
    for τ0 in τs
        closed = a0 - a1 * exp(-Ω^2 * τ0^2 / 4)
        num = sum(ws[k] * ρ(xs[k] * τ0) * exp(-xs[k]^2) / sqrt(π) for k in eachindex(xs))
        bound = -3ħ / (32π^2 * c^3 * τ0^4)
        ratio = num / abs(bound)
        worst = min(worst, ratio)
        push!(rows, Dict("tau0_s" => τ0, "lhs" => num, "lhs_closed" => closed, "bound" => bound, "ratio" => ratio))
    end
    pointmin = a0 - a1
    Dict("t" => ts, "rho_t" => ρ.(ts), "rows" => rows, "worst_ratio" => worst, "holds" => worst >= -1,
         "rho_min_pointwise" => pointmin, "rho_mean" => a0, "V_m3" => V, "Omega" => Ω,
         "max_closed_numeric_dev" => maximum(abs(x["lhs"] - x["lhs_closed"]) / max(abs(x["lhs_closed"]), abs(x["bound"]), 1e-300) for x in rows),
         "notes" => ["⟨:T00:⟩ is the vacuum-subtracted energy density; in the source-free vacuum region Ω the Hadamard parametrix equals the Minkowski one, so Hadamard renormalisation = normal ordering here",
                     "pointwise ⟨:T00:⟩ < 0 is allowed (minimum = $(round(pointmin, sigdigits = 3)) J/m³ at the worst phase); only sampled averages are bounded",
                     "references: Ford & Roman, PRD 55, 2082 (1997); Fewster & Eveson, PRD 58, 084010 (1998); Fewster & Pfenning, J. Math. Phys. 47, 082303 (2006)",
                     "single plane-wave mode in volume V: the margin is smallest for V ~ λ³ (diffraction-limited); macroscopic beams are many orders inside the bound"])
end

route!("POST", "/api/spdc/spectrum", (q, b) -> sp_spectrum(b))
route!("POST", "/api/spdc/map", (q, b) -> sp_map(b))
route!("POST", "/api/spdc/jsa", (q, b) -> sp_jsa(b))
route!("POST", "/api/spdc/squeeze", (q, b) -> sp_squeeze(b))
route!("POST", "/api/spdc/qei", (q, b) -> sp_qei(b))
route!("GET", "/api/spdc/reference", q -> Dict("best" => SP_BEST, "thermal" => sp_thermal_table(), "pulsed" => sp_pulse_limits(),
    "eta_presets" => [Dict("label" => "α=0.10 dimer, lossless (η_SHG,0/I, joint.txt)", "eta_I" => 3.58983e-9, "Q" => 5650),
                      Dict("label" => "α=0.10 dimer, loss cap Qm=2000 (η_total 7.56e-11 × top-normal share 0.371; loaded Q = (1/5650 + 1/2000)⁻¹)", "eta_I" => 2.80e-11, "Q" => 1477),
                      Dict("label" => "α=0.15 dimer, lossless (η_total 1.489e-9 × 0.371)", "eta_I" => 5.52e-10, "Q" => 2260),
                      Dict("label" => "unpatterned LN film 0.3 µm (η0/I, joint.txt)", "eta_I" => 1.53926e-17, "Q" => 1)]))
