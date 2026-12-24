# FDTD of the interference cell (out/fdtd/dotcell.txt) against the model of dot_engine.jl, and the 12-term sum read from the FDTD powers.   julia tpu/dot_check.jl    -> out/fdtd/dot_check.txt
using Printf; const O = joinpath(@__DIR__, "..", "out", "fdtd"); c = [parse.(Float64, split(l, '\t')) for l in readlines(joinpath(O, "dotcell.txt"))[2:end]]
rows = [split(l, '\t') for l in readlines(joinpath(O, "corner.txt"))]; m = first(x for x in rows if x[2] == "2x2" && parse.(Float64, x[3:8]) == [0, 0, 0, 1.31, 0, 0]); u, d = sqrt(parse(Float64, m[9])), sqrt(parse(Float64, m[10])) * cis(-deg2rad(parse(Float64, m[11])))
S = [u d; d u]; md = sin(1.8π / 20); model(a, b, q) = (v = S * [md * a, md * b * cis(0.7 + q * π / 2)]; (abs2(v[1]), abs2(v[2]))); io = open(joinpath(O, "dot_check.txt"), "w"); pr(x) = (println(x); println(io, x))
# The FDTD source has its own unit of power: one factor for all runs, from the total light. The cell is then calibrated as in the machine: its two weights from pairs 1 and 2, used on pairs 3 to 12.
unit = sum(r[4] + r[5] for r in c) / sum(sum(model(r[1], r[2], r[3])) for r in c); dev = [(r[4] - r[5]) / unit - (-)(model(r[1], r[2], r[3])...) for r in c]
pr(@sprintf("difference of the two outputs, FDTD against the model of dot_engine.jl: largest deviation %.4f of full scale (24 runs, one common factor)", maximum(abs, dev) / 2md^2))
g(q) = [r for r in c if r[3] == q]; w = [sum((r[4] - r[5]) * r[1] * r[2] for r in g(q)[1:2]) / sum((r[1] * r[2])^2 for r in g(q)[1:2]) for q in 0:1]
est = [sum((g(q)[i][4] - g(q)[i][5]) * w[q+1] for q in 0:1) / sum(abs2, w) for i in 3:12]; ex = [g(0)[i][1] * g(0)[i][2] for i in 3:12]
pr(@sprintf("10 products after calibration on two others: largest error %.4f; their sum %.4f, exact %.4f", maximum(abs, est - ex), sum(est), sum(ex)))
bad = [(g(0)[i][4] - g(0)[i][5]) / w[1] * (g(0)[i][2] < 0 ? -1 : 1) for i in 3:12]; pr(@sprintf("control, sign of b lost: sum %.4f", sum(bad))); close(io)
