# Export pgfplots tables for LaTeX/ln_nonlinear_design.tex from results/ln_design and results/vacuumqed.
# Usage: julia --project=. scripts/91_ln_export_tex.jl     (no recomputation; parses the result files only)
using DelimitedFiles, Printf
const R = joinpath(@__DIR__, "..", "results")
const D = joinpath(@__DIR__, "..", "..", "..", "LaTeX", "data")
rl(p...) = (f = joinpath(R, p...); isfile(f) ? readlines(f) : String[])
num(l, key) = (m = match(Regex(key * raw"\s*=?\s*([-+]?[\d.]+(?:e[-+]?\d+)?)"), l); m === nothing ? NaN : parse(Float64, m[1]))
function wdat(name, hdr, rows)
    open(joinpath(D, name), "w") do io
        println(io, hdr)
        for r in rows
            println(io, join([x isa AbstractString ? x : @sprintf("%.6g", x) for x in r], " "))
        end
    end
    println("wrote ", name, " (", length(rows), " rows)")
end

# --- SHG: family A vs alpha (shg_design.csv: label, α, Λ, λr, Q, η, η1e4, η2e3, η5e2, film, η1nm, ...)
C = readdlm(joinpath(R, "ln_design", "shg_design.csv"), ',')
for (lab, f) in (("dimer t0.3 full f0.7", "ln_shg_famA.dat"), ("dimer t0.3 e0.15 f0.5", "ln_shg_famB.dat"), ("dimer t0.6 e0.3 f0.7", "ln_shg_famC.dat"))
    rows = [(C[i, 2], C[i, 5], C[i, 6], C[i, 7], C[i, 8], C[i, 9], C[i, 10]) for i in 1:size(C, 1) if C[i, 1] == lab]
    wdat(f, "alpha Q eta eta1e4 eta2e3 eta5e2 film", rows)
end
for w in (10, 11, 12)
    S = readdlm(joinpath(R, "ln_design", "shg_twin_w2c$(w)_spectrum.csv"), ',')
    wdat("ln_shg_twin$(w).dat", "lam_nm eta", [(1e3S[i, 1], S[i, 2]) for i in 1:size(S, 1)])
end

# --- SPDC 2D map: cuts and NA curve
M = readdlm(joinpath(R, "ln_design", "spdc_map.csv"), ',')       # sx sy meta film peak λpeak
wdat("ln_spdc_cut_y.dat", "s meta film", [(M[i, 2], M[i, 3], M[i, 4]) for i in 1:size(M, 1) if M[i, 1] == 0])
wdat("ln_spdc_cut_x.dat", "s meta film", [(M[i, 1], M[i, 3], M[i, 4]) for i in 1:size(M, 1) if M[i, 2] == 0])
na = [(num(l, "NA"), num(l, "metasurface"), num(l, raw"film\(air side\)")) for l in rl("ln_design", "spdc_map.txt") if occursin("(circle)", l)]
wdat("ln_spdc_na.dat", "NA meta film", na)

# --- pillars: best air-side enhancement per period, per thickness (spdc_pillars.csv: t Λ w/Λ air sub film_air film_sub)
P = readdlm(joinpath(R, "ln_design", "spdc_pillars.csv"), ',')
Λs = sort(unique(P[:, 2]))
rows = map(Λs) do Λ
    v = [maximum(P[i, 4] / P[i, 6] for i in 1:size(P, 1) if P[i, 1] == t && P[i, 2] == Λ) for t in (0.3, 0.6, 0.9)]
    f = [maximum(P[i, 4] / P[i, 7] for i in 1:size(P, 1) if P[i, 1] == t && P[i, 2] == Λ) for t in (0.3, 0.6, 0.9)]
    (Λ, v..., f...)
end
wdat("ln_pillars.dat", "Lam air03 air06 air09 fwd03 fwd06 fwd09", rows)

# --- pyramids (spdc_pyramid.txt lines "θsw=.. r=.. wb=.. wt=..: peak enh .. ; 50-nm .. ; at 1.576 ..")
py = [(num(l, "θsw"), num(l, " r"), num(l, "wb"), num(l, "peak enh"), num(l, raw"50-nm \(1550-1600\)")) for l in rl("ln_design", "spdc_pyramid.txt") if occursin(r"^  θsw=", l)]
isempty(py) || wdat("ln_pyramid.dat", "theta r wb peak band50", py)

# --- vacuum: rho across the Au gap, single half-space, grating convergence, pull-in
pv = rl("vacuumqed", "port_validation.txt")
wdat("ln_rho_augap.dat", "zfrac rho rho_vq", [(num(l, "z/a"), num(l, "  rho"), num(l, "VacuumQED rho")) for l in pv if occursin(r"^  z/a=.*VacuumQED rho", l)])
wdat("ln_rho_half.dat", "z_nm rho", [(num(l, "z"), num(l, "rho")) for l in pv if occursin(r"^  z=\s+\d+ nm rho", l)])
wdat("ln_grating_conv.dat", "orders rho03 P", [(num(l, "±"), num(l, raw"rho\(0\.3a\)"), num(l, raw"P\(0\.3a\)")) for l in rl("vacuumqed", "port_grating.txt") if occursin(r"^  ±\d+ orders", l)])
hs = [(num(l, "τ"), abs(num(l, "rel.dev from coincidence"))) for l in pv if occursin(r"^  τ=", l)]
wdat("ln_hadamard_tau.dat", "tau reldev", hs)
hx = [(num(l, "Δx"), abs(num(l, "rel.dev"))) for l in pv if occursin(r"^  Δx=", l)]
wdat("ln_hadamard_dx.dat", "dx reldev", hx)
au = rl("ln_design", "audit.txt")
pl = [(num(l, "g"), abs(num(l, "P̄")), abs(num(l, "unpatterned membrane"))) for l in au if occursin("suspended twin grating", l)]
isempty(pl) || wdat("ln_pullin.dat", "g Pgrating Pfilm", pl)
pm = rl("vacuumqed", "pullin.txt")
wdat("ln_pullin_film.dat", "t g P", [(num(l, "t"), num(l, "g"), abs(num(l, "P"))) for l in pm if occursin(r"^  t=.* g=", l)])
for M in (5, 7, 9)
    f = joinpath(R, "ln_design", "pyr_conv_M$(M).csv")
    isfile(f) || continue
    X = readdlm(f, ',')
    wdat("ln_pyr_conv_M$(M).dat", "lam_nm meta film enh", [(1e3X[i, 1], X[i, 2], X[i, 3], X[i, 4]) for i in 1:size(X, 1)])
end
