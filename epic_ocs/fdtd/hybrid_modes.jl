# 90 degree hybrid for the summing multiplier: a 4 x 4 multimode coupler, inputs on guides 1 and 3 (or 2 and 4), found by mode propagation; the winner is checked by FDTD (dot_fdtd.jl hybrid).
#   julia -t 8 --project=../../julia/MetaFD hybrid_modes.jl      -> ../out/fdtd/hybrid_modes.txt
include("mmi_modes.jl")
"Transfer h[output, input, length] of a box W with guides of width w at ys."
function transfer(W, Ls, ys, w; lam = 1.31, ns = ncore(lam))
    y = range(-W / 2 - 3, W / 2 + 3; length = 2401); dy = step(y); wt(u, wd) = abs(u) <= wd / 2 ? 1 / ns^2 : 1 / NC^2; gm = pic_slab_mode(ns, NC, w, lam; pol = :H); Q = wt.(y, W)
    G = [begin f = gm.profile.(y .- c); f ./ sqrt(gm.neff * sum(f .^ 2 .* wt.(y .- c, w)) * dy) end for c in ys]; ms = [m for m in (pic_slab_mode(ns, NC, W, lam; pol = :H, m = m) for m in 0:30) if !isnan(m.neff)]
    B = [begin f = m.profile.(y); f ./ sqrt(m.neff * sum(f .^ 2 .* Q) * dy) end for m in ms]; ne = [m.neff for m in ms]; o = [sum(G[i] .* B[k] .* Q) * dy * sqrt(gm.neff * ne[k]) for i in eachindex(ys), k in eachindex(B)]; k0 = 2π / lam
    [o * Diagonal(cis.(k0 .* ne .* L)) * transpose(o) for L in Ls]
end
"Two diode pairs, outputs (p, q) and (r, s). kI, kQ: complex weight of a b* in each difference. worst: smallest root of wI^2 + wQ^2 over the unknown phase (ideal 0.5); imb: largest share of |a|^2 or |b|^2 left in a difference; tot: light kept."
function quality(h, ia, ib; pairs = ((1, 4), (2, 3)))
    x(o) = h[o, ia] * conj(h[o, ib]); k = [x(p) - x(q) for (p, q) in pairs]; s = sum(abs2, k); worst = sqrt(max(0, (s - abs(sum(k .^ 2))) / 2)); imb = maximum(abs(abs2(h[p, i]) - abs2(h[q, i])) for (p, q) in pairs for i in (ia, ib)); (worst = worst, imb = imb, tot = sum(abs2, h[:, [ia, ib]]) / 2, ang = rad2deg(angle(k[1] / k[2])))
end
if abspath(PROGRAM_FILE) == @__FILE__
    ALLP = (((1, 4), (2, 3)), ((1, 2), (3, 4)), ((1, 3), (2, 4))); jobs = [(W, w, f) for W in 9.0:0.25:13.0 for w in (1.6, 2.0, 2.4) for f in 0.22:0.01:0.27 if f * W - w >= 0.6 && 1.5f * W + w / 2 <= W / 2 + 0.1]; R = Vector{Any}(undef, length(jobs)); Ls = 60:0.5:330
    Threads.@threads for i in eachindex(jobs); (W, w, f) = jobs[i]; best = nothing; for (L, h) in zip(Ls, transfer(W, Ls, f * W .* (-1.5:1:1.5), w)), (a, b) in ((1, 3), (1, 2), (2, 3), (1, 4)), p in ALLP; q = quality(h, a, b; pairs = p); s = q.worst - 0.5q.imb - 1e-4L; (best === nothing || s > best[1]) && (best = (s, W, w, f * W, L, a, b, p, q)); end; R[i] = best; end
    sort!(R; by = first, rev = true); open("../out/fdtd/hybrid_modes.txt", "w") do io; for r in R[1:12]; l = @sprintf("W %.2f guide %.1f pitch %.3f L %.1f inputs %d,%d pairs %s: worst weight %.4f (ideal 0.5) imbalance %.4f light kept %.4f angle %.1f", r[2:7]..., string(r[8]), r[9]...); println(l); println(io, l); end; end
end
