# Second round of the crossing design: width profile through four free numbers (width at 0, l/3, 2l/3 and the length l), random search with 2D FDTD, then its corners.
#   ./gpu.sh epic_cross2.jl          a list w0,w1,w2,l as argument skips the search and only does its tolerances.  Writes out/cross2.txt and out/crossing.json (copied to fdtd/crossing.json, read by gen_pic.py)
include("parts.jl"); mkpath("out"); BACKEND isa CPU || CUDA.allowscalar(false)
wprof(u, p) = (t = min(abs(u) / p[4], 1.0); w = (p[1], p[2], p[3], 1.0); s = (0, 1 / 3, 2 / 3, 1); sum(w[i] * prod((t - s[j]) / (s[i] - s[j]) for j in 1:4 if j != i) for i in 1:4))
function xing(p; dw = 0.0, dt = 0.0, dT = 0.0, lam = 1.31, sigma = 0.0, seed = 1, S = 32.0)
    n, c = index(; lam = lam, t = 0.4 + dt, dT = dT); c0 = S / 2; e = [rough(sigma, 0.05, 50seed + i) for i in 1:4]; tab = [wprof(u, p) for u in 0:0.01:S]; w(u) = (abs(u) >= p[4] ? 1.0 : tab[1+round(Int, abs(u) / 0.01)]) + dw
    Part(inside = (x, y) -> between(y - c0, -w(x - c0) / 2 + e[1](x), w(x - c0) / 2 + e[2](x)) || between(x - c0, -w(y - c0) / 2 + e[3](y), w(y - c0) / 2 + e[4](y)), ncore = n, nclad = c, lam = lam, src = [(Guide(2.5, c0, 1.0 + dw), 1.0 + 0im)], mon = ["in1" => Guide(4.0, c0, 1.0 + dw), "out" => Guide(S - 3.0, c0, 1.0 + dw)])
end
function run_(ps, kw; map = false, h = 0.05)
    res = Any[]; for i in 1:12:length(ps); q = ps[i:min(i + 11, end)]; k = kw[i:min(i + 11, end)]; pt = [xing(a; b...) for (a, b) in zip(q, k)]; r = solve(pt, 32.0, 32.0; h = h, passes = 1.8)
        for j in eachindex(q); push!(res, (t = r.P[j]["out"] / r.P[j]["in1"], x = vpower(r, j, pt[j], 16.0, 29.0, 1.0) / r.P[j]["in1"], b = r.B[j]["in1"] / r.P[j]["in1"])); end; map && save_map("out/cross_best.map", r.fields[:, :, 1], r.core[:, :, 1], 0.05); GC.gc(); BACKEND isa CPU || CUDA.reclaim(); end; res end
rng = MersenneTwister(3); x = isempty(ARGS) ? [2.7, 1 + 1.7 * 8 / 9, 1 + 1.7 * 5 / 9, 9.0] : parse.(Float64, split(ARGS[1], ",")); best = -1.0; ok(p) = 4 <= p[4] <= 11.5 && all(1.0 .<= p[1:3] .<= 4.2) && minimum(wprof(u, p) for u in 0:0.1:p[4]) >= 0.95
open("out/cross2.txt", "w") do io; pr(a...) = (println(a...); println(io, a...); flush(io)); pr("case\tparameters\tthrough\tloss_dB\tcrosstalk_dB\tback_dB")
    for round_ in (isempty(ARGS) ? (1:9) : (1:0)); s = 0.45 * 0.68^(round_ - 1); c = [x]; while length(c) < 24; p = x .+ s .* randn(rng, 4) .* [1, 1, 1, 2.5]; ok(p) && push!(c, p); end
        r = run_(c, fill((;), 24)); i = argmax(getfield.(r, :t)); r[i].t > best && (global best = r[i].t; global x = c[i]); pr("round $round_\t", round.(x, digits = 3), "\t", round(best, digits = 5), "\t", round(pic_dB(best), digits = 4)); end
    xr = round.(x, digits = 3); k = [[(;)]; [(dw = a, dt = b, dT = T) for a in (-0.03, 0.03) for b in (-0.02, 0.02) for T in (-67.0, 98.0)]; [(lam = l,) for l in (1.271, 1.291, 1.331)]; [(sigma = s, seed = q) for s in (0.002, 0.004) for q in 1:4]]
    for (a, r) in zip(k, run_(fill(xr, length(k)), k; map = false)); pr("corner\t", a, "\t", round(r.t, digits = 5), "\t", round(pic_dB(r.t), digits = 4), "\t", round(pic_dB(r.x), digits = 1), "\t", round(pic_dB(r.b), digits = 1)); end; rb = run_([xr], [(;)]; map = true)[1].t; for h in (0.04, 0.033); r = run_([xr], [(;)]; h = h)[1]; pr("grid\t$h um\t", round(r.t, digits = 5), "\t", round(pic_dB(r.t), digits = 4)); end
    write("out/crossing.json", "{\"w_um\": [$(xr[1]), $(xr[2]), $(xr[3])], \"l_um\": $(xr[4]), \"loss_dB\": $(round(-pic_dB(rb), digits = 4)), \"source\": \"fdtd/epic_cross2.jl, 2D FDTD\"}\n")
end
