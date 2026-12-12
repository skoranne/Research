# Export data tables for the pgfplots figures of LaTeX/compact4_nonlinear_maxwell.tex.
#   julia --project=. scripts/90_export_tex.jl          (~1 min, CPU, 1 thread)
# Cheap quantities are recomputed (dispersion, kink first-integral level sets, operator convergence,
# short subgrid runs); expensive / GPU results are parsed from results/**/summary*.txt.
using MetaFD, Printf
include(joinpath(@__DIR__, "..", "src", "subgrid1d.jl"))
using .SubGrid1D

const RES = joinpath(@__DIR__, "..", "results")
const OUT = normpath(joinpath(@__DIR__, "..", "..", "..", "LaTeX", "data")); mkpath(OUT)
function wtable(name, header, rows)
    open(joinpath(OUT, name), "w") do io
        println(io, join(header, " "))
        for r in rows
            println(io, join((x isa AbstractString ? x : (isfinite(x) ? @sprintf("%.10g", x) : "nan") for x in r), " "))
        end
    end
    println("wrote ", name, " (", length(rows), " rows)")
end
nums(s) = [parse(Float64, m.match) for m in eachmatch(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?", s)]

# ---------------------------------------------------------------- A. dispersion
θs = range(1e-3, π; length = 400)
sch = [:yee2, :exp4, :compact4, :compact6]
ν4 = 0.9 / stability_rho(STAGGERED[:compact4])
wtable("dispersion.dat", ["theta", "yee2", "exp4", "compact4", "compact6", "c4lf", "yeelf"],
       [[θ; [modified_wavenumber(STAGGERED[s], θ) / θ for s in sch];
         2asin(ν4 * modified_wavenumber(STAGGERED[:compact4], θ) / 2) / (ν4 * θ);
         2asin(0.9 * modified_wavenumber(STAGGERED[:yee2], θ) / 2) / (0.9 * θ)] for θ in θs])
wtable("kappa.dat", ["theta", "yee2", "exp4", "compact4", "compact6"],
       [[θ; [modified_wavenumber(STAGGERED[s], θ) for s in sch]] for θ in range(0, π; length = 200)])

# ---------------------------------------------------------------- B. kink first-integral level sets
# eps_inf 2.25, chi 3 (eps_s 5.25), w0 1, beta 0.15, gamma 0.05 (single pole, results/derivation)
const εi, χ, w0, β, γ = 2.25, 3.0, 1.0, 0.15, 0.05
function levelsets(v, levels; Emin = -3.0, Emax = 3.0, n = 800, file)
    Φ(E) = E / v^2 - εi * E - β * E^2 - γ * E^3
    Dn(E) = 1 / v^2 - εi - 2β * E - 3γ * E^2
    N0(E) = w0^2 / v^2 * (χ * E - Φ(E))
    Es = collect(range(Emin, Emax; length = n))
    # S(E) = int_0^E Dn N0 (exact polynomial integral via fine trapezoid from 0)
    S = similar(Es)
    for (k, E) in enumerate(Es)
        m = 400; s = range(0, E; length = m); f = Dn.(s) .* N0.(s)
        S[k] = (E / (m - 1)) * (sum(f) - (f[1] + f[end]) / 2)
    end
    rows = Vector{Vector{Float64}}()
    for c in levels
        Wp = [Dn(E) > 0 && (c + 2S[k]) >= 0 ? sqrt((c + 2S[k])) / Dn(E) : NaN for (k, E) in enumerate(Es)]
        # upper branch forward, lower branch backward; finite runs only (one NaN row per break)
        # so the pgfplots tables stay small (TeX main memory)
        for (ks, sg) in ((eachindex(Es), 1.0), (reverse(eachindex(Es)), -1.0))
            for k in ks
                w = sg * Wp[k]
                if isfinite(w) && abs(w) <= 2.0
                    push!(rows, [Es[k], w, c])
                elseif !isempty(rows) && isfinite(rows[end][1])
                    push!(rows, [NaN, NaN, c])
                end
            end
            (!isempty(rows) && isfinite(rows[end][1])) && push!(rows, [NaN, NaN, c])
        end
    end
    wtable(file, ["E", "W", "level"], rows)
    K = 1 / v^2 - (εi + χ); disc = β^2 + 4γ * K
    eq = [0.0; disc >= 0 ? [(-β + sqrt(disc)) / (2γ), (-β - sqrt(disc)) / (2γ)] : Float64[]]
    sing = filter(isreal, [(-2β + sq) / (6γ) for sq in (sqrt(complex(4β^2 + 12γ * (1 / v^2 - εi))) .* [1, -1])])
    eq, real.(sing)
end
eqA, singA = levelsets(0.40, [0.1, 0.5, 1.5, 3.0, 5.76, 9.0, 14.0]; Emin = -1.2, Emax = 1.0, file = "kink_levels_v040.dat")
eqB, singB = levelsets(0.55, [-0.3, -0.1, 0.0, 0.1, 0.3, 0.6]; Emin = -1.6, Emax = 1.0, file = "kink_levels_v055.dat")
wtable("kink_equilibria.dat", ["v", "E", "W"], [[[0.40, e, 0.0] for e in eqA]; [[0.55, e, 0.0] for e in eqB]])
println("v=0.40 equilibria ", eqA, " singular ", singA, "; v=0.55 equilibria ", eqB, " singular ", singB)
# bifurcation diagram: equilibria E*(v) of gamma E^2 + beta E - K = 0, K = 1/v^2 - eps_s
rows = Vector{Vector{Float64}}()
for v in range(0.35, 0.72; length = 600)
    K = 1 / v^2 - (εi + χ); d = β^2 + 4γ * K
    push!(rows, [v, 0.0, d >= 0 ? (-β + sqrt(d)) / (2γ) : NaN, d >= 0 ? (-β - sqrt(d)) / (2γ) : NaN])
end
wtable("kink_bifurcation.dat", ["v", "E0", "Ep", "Em"], rows)
vBP = 1 / sqrt(εi + χ); vLP = 1 / sqrt(εi + χ - β^2 / (4γ))
wtable("kink_bp.dat", ["v", "E", "type"], [[vBP, 0.0, "BP"], [vLP, -β / (2γ), "LP"]])
println(@sprintf("BP v=%.6f LP v=%.6f (single-pole dimensional model)", vBP, vLP))

# ---------------------------------------------------------------- C. operator convergence (1D truncation)
f(x) = sin(2π * x) + 0.5cos(6π * x); fp(x) = 2π * cos(2π * x) - 3π * sin(6π * x)
rows = Vector{Vector{Float64}}()
for N in (16, 32, 64, 128, 256)
    h = 1 / N; x = (0:N-1) .* h
    errs = [maximum(abs.(staggered_derivative(f.(x), h, STAGGERED[s]; fwd = true) .- fp.(x .+ h / 2))) for s in sch]
    push!(rows, [h; errs])
end
wtable("opconv.dat", ["h", "yee2", "exp4", "compact4", "compact6"], rows)

# ---------------------------------------------------------------- D. subgrid (short re-runs)
gauss(x0, w) = (x, t) -> exp(-((x - t - x0) / w)^2); hgauss(x0, w) = (x, t) -> -exp(-((x - t - x0) / w)^2)
function mkP(s, hc, r, ν; epsF = 1.0)
    Nc = round(Int, 20 / hc)
    P = SGProblem(SGBlock(Nc, hc, 0.0; scheme = s, pecL = true), SGBlock(Nc * r, hc / r, 20.0; scheme = s, eps = epsF),
                  SGBlock(Nc, hc, 40.0; scheme = s, pecR = true), r, ν * hc)
    set_pulse!(P, x -> gauss(10, 1)(x, 0), hgauss(10, 1)); P
end
ρ = Dict(:yee2 => 1.0, :compact4 => 1.2)
cases = [(:yee2, 2, 1.0), (:yee2, 4, 4.0), (:compact4, 2, 1.0), (:compact4, 4, 4.0)]
traces = map(cases) do (s, r, e)
    P = mkP(s, 0.1, r, 0.99 / ρ[s]; epsF = e); W0 = sg_step!(P); tr = Float64[]; ts = Float64[]
    for n in 1:20_000
        W = sg_step!(P); n % 100 == 0 && (push!(ts, P.t); push!(tr, (W - W0) / W0))
    end
    ts, tr
end
wtable("subgrid_energy.dat", ["n", "yee2r2", "yee2r4e4", "c4r2", "c4r4e4"],
       [[100k; [traces[j][2][k] for j in 1:4]] for k in eachindex(traces[1][1])])
function refl(s, r, hc, νρ)
    ν = νρ / ρ[s]; P = mkP(s, hc, r, ν)
    set_pulse!(P, x -> gauss(6, 0.4)(x, 0), hgauss(6, 0.4))
    U = SGUniform(SGBlock(round(Int, 60 / hc), hc, 0.0; scheme = s, pecL = true, pecR = true), ν * hc, 0.0)
    U.B.E .= gauss(6, 0.4).(xE(U.B), 0); U.B.H .= hgauss(6, 0.4).(xH(U.B), -U.dt / 2)
    ip = round(Int, 10 / hc) + 1; nst = round(Int, 38 / P.dt)
    sp = zeros(nst); su = zeros(nst); tt = zeros(nst)
    for n in 1:nst; sg_step!(P); sg_step!(U); sp[n] = P.L.E[ip]; su[n] = U.B.E[ip]; tt[n] = P.t; end
    inc = [t < 14 ? su[n] : 0.0 for (n, t) in enumerate(tt)]; rf = [t >= 14 ? sp[n] - su[n] : 0.0 for (n, t) in enumerate(tt)]
    ks = exp.(range(log(0.02 / hc), log(1.2 / hc); length = 50))
    A(sig) = [abs(sum(sig[n] * cis(k * (n - 1) * P.dt) for n in eachindex(sig))) for k in ks]
    ks .* hc, A(rf) ./ A(inc)
end
rc = [refl(:yee2, 2, 0.05, 0.6), refl(:yee2, 4, 0.05, 0.6), refl(:compact4, 2, 0.05, 0.6), refl(:compact4, 4, 0.05, 0.6),
      refl(:yee2, 3, 0.05, 0.9)]
wtable("subgrid_reflection.dat", ["kh", "yee2r2", "yee2r4", "c4r2", "c4r4", "yee2r3nu09"],
       [[rc[1][1][k]; [rc[j][2][k] for j in 1:5]] for k in eachindex(rc[1][1])])
# convergence + alias table parsed from results/subgrid/summary.txt
rows = Vector{Vector{Any}}()
for l in eachline(joinpath(RES, "subgrid", "summary.txt"))
    m = match(r"^\s+(yee2|compact4)\s+nu\*rho=([\d.]+)\s+(uniform|r=\d)\s+errors\s+(.*)rates", l)
    if m !== nothing
        e = nums(m.captures[4]); push!(rows, Any[m.captures[1] * "-" * replace(m.captures[3], "=" => "") * "-" * m.captures[2]; e])
    end
    m = match(r"^\s+(yee2|compact4)\s+r=(\d) nu\*rho=([\d.]+) .*errors\s+(.*) rates", l)
    if m !== nothing
        e = nums(m.captures[4]); push!(rows, Any[m.captures[1] * "-r" * m.captures[2] * "-" * m.captures[3]; e])
    end
end
open(joinpath(OUT, "subgrid_conv.dat"), "w") do io
    println(io, "h ", join((r[1] for r in rows), " "))
    for (k, h) in enumerate([0.2, 0.1, 0.05, 0.025])
        println(io, h, " ", join((@sprintf("%.6g", r[1+k]) for r in rows), " "))
    end
end
println("wrote subgrid_conv.dat (", length(rows), " series)")

# ---------------------------------------------------------------- E. parsed results
# kink PDE check
rows = Vector{Vector{Float64}}()
for l in eachline(joinpath(RES, "derivation", "kink_pde_check.txt"))
    m = match(r"^\s+N=\s*(\d+)\s+rel\. max error after.*= ([\d.e+-]+)", l)
    m === nothing || push!(rows, [parse(Float64, m.captures[1]), parse(Float64, m.captures[2])])
end
wtable("kink_pde.dat", ["N", "err"], rows)
# nonlinear phase velocity (results/nonlinear1d D)
s = read(joinpath(RES, "nonlinear1d", "summary.txt"), String)
rows = [nums(m.match)[[1, 2, 3, 5]] for m in eachmatch(r"a=[\d.]+\s+weakly-nonlinear dv=\S+\s+PDE \S+\s+K=0 orbit \S+", s)]
wtable("phase_velocity.dat", ["a", "weakly", "pde", "orbitC0"], rows)
rows = [nums(m.match)[[1, 3, 5, 7]] for m in eachmatch(r"I = [\de+.]+ W/cm\^2: \|E\(f\)\| \S+\s+\|E\(2f\)\|/\|E\(f\)\| \S+\s+\|E\(3f\)\|/\|E\(f\)\| \S+", s)]
wtable("harmonics.dat", ["I", "E1", "r2", "r3"], rows)
# NLSE convergence (d)
s = read(joinpath(RES, "nlse", "summary.txt"), String)
rows = Vector{Vector{Float64}}()
ser = [nums(split(m.match, "errs")[2])[1:5] for m in eachmatch(r"dz=z0/64,128,256,512,1024 errs [^l]*", s)]
for (k, d) in enumerate((64, 128, 256, 512, 1024))
    push!(rows, [1 / d; [x[k] for x in ser]])
end
wtable("nlse_conv.dat", ["dz", "ssfm", "rk4ip", "gnlse", "rk4gnlse"], rows)
# 3D convergence
s = read(joinpath(RES, "fdtd3d", "conv.txt"), String)
ser = Dict{String, Vector{Float64}}()
for m in eachmatch(r"(yee2|compact4)\s+(leapfrog|Yoshida4|Yoshida6)\s+errors\s+([\d.e\s+-]+?)\s+orders", s)
    ser[m.captures[1] * m.captures[2]] = nums(m.captures[3])
end
ks = ["yee2leapfrog", "compact4leapfrog", "compact4Yoshida4", "compact4Yoshida6"]
wtable("conv3d.dat", ["N"; ks], [[N; [ser[k][i] for k in ks]] for (i, N) in enumerate((16, 24, 32, 48))])

# ---------------------------------------------------------------- F. gold, unit cell, NESL (parsed)
# gold: FDTD vs Mie, err Qext vs h for the four interface laws (host n = 1.33)
s = read(joinpath(RES, "gold", "summary.txt"), String)
g = Dict{Tuple{String, String, Float64}, Vector{Float64}}()
for m in eachmatch(r"^\s+(yee2|compact4)\s+(kottke|series|staircase|volume)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)"m, s)
    v = parse.(Float64, m.captures[3:7])            # host h errQext errQabs errQsca
    g[(m.captures[1], m.captures[2], v[1])] = get(g, (m.captures[1], m.captures[2], v[1]), Float64[])
    push!(g[(m.captures[1], m.captures[2], v[1])], v[2], v[3])
end
laws = ["staircase", "series", "kottke", "volume"]
for sc in ("yee2", "compact4"), host in (1.33,)
    hs = sort(unique([k[3] for k in keys(g)]); rev = true)
    hs = filter(h -> haskey(g, (sc, "kottke", host)) || true, hs)
    rows = Vector{Vector{Float64}}()
    for h in (4.0, 2.0, 1.0, 0.5)
        r = Float64[h]
        for l in laws
            v = get(g, (sc, l, host), Float64[])
            i = findfirst(k -> v[k] == h, 1:2:length(v))
            push!(r, i === nothing ? NaN : v[2i])
        end
        all(isnan, r[2:end]) || push!(rows, r)
    end
    wtable("gold_conv_$(sc).dat", ["h"; laws], rows)
end
# Au pillar library at 800 nm
rows = [parse.(Float64, split(l, ",")) for l in readlines(joinpath(RES, "gold", "pillar_800nm.csv"))[2:end] if !isempty(strip(l))]
wtable("au_pillar.dat", ["w", "H", "abst", "phase"], rows)
# unit cell: slab vs TMM
s = read(joinpath(RES, "unitcell", "validation.txt"), String)
ser = Dict{String, Vector{Float64}}()
for m in eachmatch(r"^\s+(yee2|exp4|compact4|compact6)\s+res30 (\S+)\s+res60 (\S+)\s+res120 (\S+)"m, s)
    ser[m.captures[1]] = parse.(Float64, m.captures[2:4])
end
wtable("unitcell_slab.dat", ["res", "yee2", "exp4", "compact4", "compact6"],
       [[r; [ser[k][i] for k in ("yee2", "exp4", "compact4", "compact6")]] for (i, r) in enumerate((30, 60, 120))])
# NESL vs KA throughput (lin compact4 leapfrog): best KA Thomas layout vs NESL rd-scan (valid --dag=0 for long lines)
nesl = normpath(joinpath(@__DIR__, "..", "..", "..", "nesl", "results", "perf_tables.txt"))
function nesl_export(nesl)
    rows = Vector{Vector{Float64}}()
    inlin = false
    for l in eachline(nesl)
        occursin("== lin:", l) && (inlin = true); occursin("== cn:", l) && (inlin = false)
        inlin || continue
        f = split(replace(l, "|" => " "))
        (length(f) >= 20 && all(x -> tryparse(Float64, x) !== nothing, f[1:2])) || continue
        L, n = parse(Float64, f[1]), parse(Float64, f[2])
        val(x) = (y = tryparse(Float64, replace(x, "!" => "")); (y === nothing || occursin("!", x)) ? NaN : y)
        kax, kay, cgrd, cgNrd = val(f[3]), val(f[4]), val(f[7]), val(f[12])
        nesl_rd = isnan(cgrd) ? cgNrd : cgrd   # default vx-cpp; --dag=0 where the default failed validation
        (isnan(kax) || isnan(nesl_rd)) && continue
        push!(rows, [L, n, max(kax, kay), nesl_rd, nesl_rd / max(kax, kay)])
    end
    wtable("nesl_lin.dat", ["L", "n", "KAbest", "NESLrd", "ratio"], rows)
end
isfile(nesl) && nesl_export(nesl)
println("done F")
println("done -> ", OUT)
