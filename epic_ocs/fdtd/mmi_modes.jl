# Scan of the multimode couplers by mode propagation (2D slab modes, power-orthogonal sum); the winners are checked by FDTD (epic_fdtd.jl mmi).
#   julia --project=../../julia/MetaFD mmi_modes.jl
using MetaFD, Printf, LinearAlgebra
const SRC = joinpath(pkgdir(MetaFD), "src"); include(joinpath(SRC, "fdtd2d_te.jl")); include(joinpath(SRC, "pic2d.jl"))
const NC = PIC_N_SIO2; ncore(lam = 1.31, t = 0.4) = pic_slab_mode(PIC_N_SIN, NC, t, lam; pol = :E).neff
"Field coefficients: transfer from a guide (width w at offset yin) through W x L into guides at +-yo."
function mpa(W, Ls, yin, yo, w; lam = 1.31, ns = ncore(lam))
    y = range(-W / 2 - 3, W / 2 + 3; length = 3001); dy = step(y); wt(u, wd) = abs(u) <= wd / 2 ? 1 / ns^2 : 1 / NC^2
    gm = pic_slab_mode(ns, NC, w, lam; pol = :H); gd(c) = begin f = gm.profile.(y .- c); f ./ sqrt(gm.neff * sum(f .^ 2 .* wt.(y .- c, w)) * dy) end
    ms = [pic_slab_mode(ns, NC, W, lam; pol = :H, m = m) for m in 0:20]; ms = [m for m in ms if !isnan(m.neff)]
    B = [begin f = m.profile.(y); f ./ sqrt(m.neff * sum(f .^ 2 .* wt.(y, W)) * dy) end for m in ms]; ne = [m.neff for m in ms]; Q = wt.(y, W)
    fi = gd(yin); fu = gd(yo); fd = gd(-yo); ov(f, k) = sum(f .* B[k] .* Q) * dy * sqrt(gm.neff * ne[k])
    a = [ov(fi, k) for k in eachindex(B)]; u = [ov(fu, k) for k in eachindex(B)]; d = [ov(fd, k) for k in eachindex(B)]; k0 = 2π / lam
    [(U = sum(a .* u .* cis.(k0 .* ne .* L)), D = sum(a .* d .* cis.(k0 .* ne .* L))) for L in Ls]
end
if abspath(PROGRAM_FILE) == @__FILE__
    rep(n, W, L, yi, yo, w) = begin r = mpa(W, [L], yi, yo, w)[1]; @printf("%-34s W %.2f L %6.2f in %+.2f out %.2f guide %.2f: up %.4f down %.4f total %.4f phase %+.1f\n", n, W, L, yi, yo, w, abs2(r.U), abs2(r.D), abs2(r.U) + abs2(r.D), rad2deg(angle(r.U / r.D))) end
    rep("drawn splitter", 7.0, 30.0, 0.0, 2.5, 1.0); rep("drawn combiner", 8.0, 60.0, 2.5, 2.5, 1.0)
    best = (0.0,)
    for W in 5.0:0.25:8.0, w in (1.6, 2.0, 2.4), yo in 1.1:0.05:2.2
        yo * 2 - w < 0.6 && continue; Ls = 10:0.25:60; for (L, r) in zip(Ls, mpa(W, Ls, 0.0, yo, w)); t = abs2(r.U) + abs2(r.D) - 2e-4L; t > best[1] && (global best = (t, W, L, yo, w)); end; end
    rep("best 1x2", best[2], best[3], 0.0, best[4], best[5])
    best = (-9.0,)
    for W in 5.0:0.25:8.0, w in (1.6, 2.0, 2.4), yo in 0.9:0.05:2.4
        (yo * 2 - w < 0.6 || yo + w / 2 > W / 2 + 0.1) && continue; Ls = 20:0.25:140
        for (L, r) in zip(Ls, mpa(W, Ls, yo, yo, w)); u, d = abs2(r.U), abs2(r.D); t = u + d - 3abs(u - d) - 0.1abs(abs(angle(r.U / r.D)) - π / 2) - 2e-4L; t > best[1] && (global best = (t, W, L, yo, w)); end; end
    rep("best 2x2", best[2], best[3], best[4], best[4], best[5])
end
