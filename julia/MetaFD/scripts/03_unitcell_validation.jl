# Unit-cell validation: (1) full-width pillar = slab vs analytic TMM, (2) ridges of varying width
# vs MEEP 1.36 (meep/unitcell_meep.py, res 60/120/240), for yee2 / compact4 / compact6.
#   julia --project=. scripts/03_unitcell_validation.jl
ENV["GKSwstype"] = "100"
using MetaFD, CUDA, KernelAbstractions, Printf, DelimitedFiles, Plots
const OUT = joinpath(@__DIR__, "..", "results", "unitcell"); mkpath(OUT)
const MEEP = joinpath(@__DIR__, "..", "meep")
log = open(joinpath(OUT, "validation.txt"), "w")
say(a...) = (s = string(a...); println(s); println(log, s); flush(log))
be = CUDA.functional() ? CUDABackend() : CPU()
λs = collect(0.50:0.01:0.70); fs = 1 ./ λs

# ---------------- (1) slab vs TMM
say("== (1) slab (w = P) vs analytic TMM, H in {0.2,0.4,0.6,0.8}, lambda 0.50..0.70 (21 pts) ==")
say("   max |t_FDTD - t_TMM| over all H, lambda")
Hs = [0.2, 0.4, 0.6, 0.8]
slab = Dict()
for sch in (:yee2, :exp4, :compact4, :compact6)
    errs = Float64[]
    for res in (30, 60, 120)
        L = CellLayout(res = res)
        r = run_cells(be, Float32, L, fill(L.P, length(Hs)), Hs, fs; scheme = sch)
        push!(errs, maximum(abs(r.t[k, m] - slab_trel(L, Hs[k], λs[m])) for k in eachindex(Hs), m in eachindex(λs)))
    end
    slab[sch] = errs
    say(@sprintf("   %-9s res30 %.2e  res60 %.2e  res120 %.2e   observed order %.2f, %.2f", sch, errs...,
                 log2(errs[1] / errs[2]), log2(errs[2] / errs[3])))
end
say("   (order is limited to ~2 by the pixel-averaged material interfaces; the compact operators\n",
    "    remove the bulk dispersion error, which dominates the Yee result)")

# ---------------- (2) ridges vs MEEP
function readmeep(f)
    D = readdlm(f, ','; skipstart = 1)
    Dict((round(D[i, 1], digits = 3), round(D[i, 3], digits = 2)) => complex(D[i, 4], D[i, 5]) for i in 1:size(D, 1))
end
ws = [0.06, 0.10, 0.14, 0.18, 0.22, 0.26, 0.30]
meep = Dict(r => readmeep(joinpath(MEEP, "uc_meep_res$r.csv")) for r in (60, 120, 240) if isfile(joinpath(MEEP, "uc_meep_res$r.csv")))
mref = haskey(meep, 240) ? 240 : 120
M(r) = [meep[r][(round(w, digits = 3), round(λ, digits = 2))] for w in ws, λ in λs]
Mref = M(mref)
say("\n== (2) ridges H=0.6, widths $(ws), vs MEEP res $mref (max over widths and 21 wavelengths) ==")
for r in sort(collect(keys(meep)))
    r == mref && continue
    say(@sprintf("   MEEP      res%3d : max|t - t_MEEP%d| = %.3e", r, mref, maximum(abs.(M(r) .- Mref))))
end
ours = Dict()
for sch in (:yee2, :compact4, :compact6), res in (60, 120, 240)
    L = CellLayout(res = res)
    r = run_cells(be, Float32, L, ws, fill(0.6, length(ws)), fs; scheme = sch)
    ours[(sch, res)] = r.t
    say(@sprintf("   MetaFD %-9s res%3d : max|t - t_MEEP%d| = %.3e   mean = %.3e  (%.2f s GPU)", sch, res, mref,
                 maximum(abs.(r.t .- Mref)), sum(abs.(r.t .- Mref)) / length(Mref), r.elapsed))
end
say(@sprintf("   MetaFD compact6 res240 vs compact4 res240: %.2e  (self-convergence)", maximum(abs.(ours[(:compact6, 240)] .- ours[(:compact4, 240)]))))
say(@sprintf("   slab (w=P) MEEP res%d vs TMM, lambda=0.6: %.3e", mref, abs(Mref[end, 11] - slab_trel(CellLayout(), 0.6, 0.6))))

# ---------------- plot at lambda = 0.6
m = 11
p1 = plot(; xlabel = "ridge width w (um)", ylabel = "|t|", title = "H=0.6 um, lambda=0.6 um", legend = :bottomleft)
p2 = plot(; xlabel = "ridge width w (um)", ylabel = "phase (rad, unwrapped)", legend = :topleft)
uw(v) = (a = angle.(v); for i in 2:length(a); while a[i] - a[i-1] > π; a[i] -= 2π; end; while a[i] - a[i-1] < -π; a[i] += 2π; end; end; a)
for (lab, v, st) in (("MEEP res$mref", Mref[:, m], :solid), ("MEEP res60", haskey(meep, 60) ? M(60)[:, m] : nothing, :dot),
                     ("MetaFD yee2 res60", ours[(:yee2, 60)][:, m], :dash), ("MetaFD compact4 res60", ours[(:compact4, 60)][:, m], :dash),
                     ("MetaFD compact6 res240", ours[(:compact6, 240)][:, m], :dashdot))
    v === nothing && continue
    plot!(p1, ws, abs.(v); marker = :o, ls = st, label = lab)
    plot!(p2, ws, uw(v); marker = :o, ls = st, label = lab)
end
savefig(plot(p1, p2; layout = (1, 2), size = (1300, 450)), joinpath(OUT, "ridge_vs_meep.png"))
close(log)
