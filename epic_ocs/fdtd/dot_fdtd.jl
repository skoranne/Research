# FDTD of the summing optical multiplier (dot-product engine).   ./gpu.sh dot_fdtd.jl tapscan | tap | cell | hybrid | cell4
#   tapscan  power taken off a bus by a side coupler (gap 0.5 um, bend 20 um) against its length      -> out/tapscan.txt
#   tap      the lengths chosen for 1/8 ... 1/2 (arguments: lengths in um), again, with corners           -> out/tap.txt
#   cell     the interference cell with signed 1.8 V amplitudes, random arm phase, both quadratures, 12 pairs    -> out/dotcell.txt
#   hybrid   the 4 x 4 coupler that gives both phases in one pass: PART...: nominal fine scan ler size heat       -> out/hybrid_PART.txt
#   cell4    12 signed pairs through that coupler, one run each (instead of two)                                          -> out/dotcell4.txt
include("parts.jl"); mkpath("out"); BACKEND isa CPU || CUDA.allowscalar(false); free!() = (GC.gc(); BACKEND isa CPU || CUDA.reclaim()); const GAPT = 0.5; const YB = 26.0; const XT = 10.0
"Bus along x at YB; tap guide below it: tip 0.15 -> 1.0 um over 8 um, straight length Ls after that, then a quarter bend down."
function tap(Ls, Lx; dw = 0.0, dt = 0.0, dT = 0.0, lam = 1.31)
    n, c = index(; lam = lam, t = 0.4 + dt, dT = dT); y1 = YB - 1.0 - GAPT; xe = XT + 8 + Ls; yc = y1 - 20.0
    ins(x, y) = begin abs(y - YB) <= (1 + dw) / 2 && return true
        XT <= x <= XT + 8 && return abs(y - y1) <= (0.15 + 0.85 * (x - XT) / 8 + dw) / 2
        XT + 8 < x <= xe && return abs(y - y1) <= (1 + dw) / 2
        x > xe && y > yc && return abs(hypot(x - xe, y - yc) - 20.0) <= (1 + dw) / 2
        y <= yc && abs(x - xe - 20.0) <= (1 + dw) / 2 end
    Part(inside = ins, ncore = n, nclad = c, lam = lam, src = [(Guide(2.5, YB, 1.0 + dw), 1.0 + 0im)], mon = ["in" => Guide(4.5, YB, 1.0 + dw), "thru" => Guide(Lx - 3.0, YB, 1.0 + dw)])
end
function taps(cs, file; map = false)
    Lx = XT + 8 + maximum(c[1] for c in cs) + 26; open("out/$file.txt", "w") do io
        println(io, "Ls_um\tdw\tdt\tdT\tlam\ttap\tthru\tback"); for i in 1:8:length(cs); q = cs[i:min(i + 7, end)]; ps = [tap(c[1], Lx; c[2]...) for c in q]; r = solve(ps, Lx, 30.0; passes = 1.3)
            for (k, c) in enumerate(q); g(s) = get(c[2], s, s == :lam ? 1.31 : 0.0); Pn = r.P[k]["in"]; l = join((c[1], g(:dw), g(:dt), g(:dT), g(:lam), vpower(r, k, ps[k], XT + 8 + c[1] + 20, 3.5, 1.0 + g(:dw)) / Pn, r.P[k]["thru"] / Pn, r.B[k]["in"] / Pn), "\t"); println(l); println(io, l); flush(io); end
            map && i == 1 && save_map("out/tap.map", r.fields[:, :, 5], r.core[:, :, 5], 0.05); free!(); end; end
end
function cell_()
    rng = MersenneTwister(11); a = round.(2 .* rand(rng, 12) .- 1, digits = 3); b = round.(2 .* rand(rng, 12) .- 1, digits = 3); m = sin(1.8π / 20); d = 0.7; res = zeros(12, 2)
    open("out/dotcell.txt", "w") do io; println(io, "a\tb\tquadrature\tup\tdown"); for q in 0:1; ps = [coupler(M22; yin = [1.6, -1.6], amp = [m * a[k], m * b[k] * cis(d + q * π / 2)]) for k in 1:12]; r = solve(first.(ps), ps[1][2], ps[1][3]; passes = 1.5)
            for k in 1:12; u, v = r.P[k]["out1"], r.P[k]["out2"]; res[k, q+1] = u - v; println(io, join((a[k], b[k], q, u, v), "\t")); end; free!(); end; end
    println("done, sums ", sum(res, dims = 1), " exact sum ", sum(a .* b))
end
h44(; L = M44.L, k...) = coupler((; M44..., L = L); yout = Y44, yc = 9.0, k...)
function hybrid(part)
    open("out/hybrid_$part.txt", "w") do io; println(io, "case\tL\tdw\tdt\tdT\tlam\tsigma\tseed\th\tback\t" * join(["$p$i$o" for i in "ab" for o in 1:4 for p in ("re", "im")], "\t"))
        go(tag, cs; h = 0.05) = for q in [cs[i:min(i + 3, end)] for i in 1:4:length(cs)]
            ps = [h44(; yin = [y], c...) for c in q for y in Y44[1:2]]; lx = maximum(p[2] for p in ps); r = solve(first.(ps), lx, 18.0; h = h, passes = 1.2)
            for (k, c) in enumerate(q); g(s, d = 0.0) = get(c, s, d); am(i) = [r.A[2k-2+i]["out$o"] / sqrt(r.P[2k-2+i]["in1"]) for o in 1:4]
                l = join((tag, g(:L, M44.L), g(:dw), g(:dt), g(:dT), g(:lam, 1.31), g(:sigma), g(:seed, 0), h, maximum(r.B[2k-2+i]["in1"] / r.P[2k-2+i]["in1"] for i in 1:2), [f(z) for i in 1:2 for z in am(i) for f in (real, imag)]...), "\t"); println(l); println(io, l); flush(io); end
            tag == "nominal" && save_map("out/hybrid.map", r.fields[:, :, 1], r.core[:, :, 1], h); free!(); end
        part == "nominal" && go("nominal", [(;)]); part == "fine" && go("fine", [(;)]; h = 0.04); part == "scan" && go("scan", [(L = M44.L + d,) for d in (-4.0, -2.0, 2.0, 4.0)]); part == "ler" && go("ler", [(sigma = 0.002, seed = s) for s in 1:4])
        part == "size" && go("corner", [(dw = 0.03,), (dw = -0.03,), (dt = 0.02,), (dt = -0.02,)]); part == "heat" && go("corner", [(dT = -67.0,), (dT = 98.0,), (lam = 1.291,), (lam = 1.331,)]) end
end
function cell4()
    rng = MersenneTwister(11); a = round.(2 .* rand(rng, 12) .- 1, digits = 3); b = round.(2 .* rand(rng, 12) .- 1, digits = 3); m = sin(1.8π / 20)
    open("out/dotcell4.txt", "w") do io; println(io, "a\tb\to1\to2\to3\to4"); ps = [h44(; yin = Y44[1:2], amp = [m * a[k], m * b[k] * cis(0.7)]) for k in 1:12]
        for q in (1:6, 7:12); r = solve(first.(ps[q]), ps[1][2], 18.0; passes = 1.2); for (i, k) in enumerate(q); l = join((a[k], b[k], (r.P[i]["out$o"] for o in 1:4)...), "\t"); println(l); println(io, l); end; free!(); end; end
end
s = isempty(ARGS) ? "tapscan" : ARGS[1]
s == "tapscan" && taps([(L, (;)) for L in (0.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0)], "tapscan")
s == "tap" && (Ls = parse.(Float64, ARGS[2:end]); taps([[(l, (;)) for l in Ls]; [(l, k) for l in Ls[[1, end]] for k in ((dw = 0.03,), (dw = -0.03,), (dT = 98.0,), (lam = 1.291,))]], "tap"; map = true))
s == "cell" && cell_()
s == "hybrid" && foreach(hybrid, ARGS[2:end])
s == "cell4" && cell4()
