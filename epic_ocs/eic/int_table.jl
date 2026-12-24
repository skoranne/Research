# Summary of pd_int_results.txt: gain, offset, energy, noise in electrons per corner.   julia int_table.jl   -> pd_int_table.txt and ../out/fdtd/integrator.txt (read by tpu/dot_engine.jl)
using Printf, Statistics; const QE = 1.602e-19; const CX = 0.68e-12; const TA = 20e-9; L = split.(readlines(joinpath(@__DIR__, "pd_int_results.txt"))); io = open(joinpath(@__DIR__, "pd_int_table.txt"), "w"); pr(x) = (println(x); println(io, x))
val(l, k) = parse(Float64, split(first(x for x in l if startswith(x, k * "=")), "=")[2]); T = [l for l in L if l[1] == "TRAN"]; N = [l for l in L if l[1] == "NOISE"]; worst = 0.0; en = 0.0
pr("corner supply temp | gain V/V  uV per 1000 e  bend %   zero mV | common mode V  droop of the zero in 330 ns mV  energy pJ | noise in electrons: reset  amplifier  total")
for c in unique((l[2], l[3], l[4]) for l in N)
    global worst, en; s = sort([l for l in T if (l[2], l[3], l[4]) == c], by = l -> parse(Float64, l[5])); q = [parse(Float64, l[5]) for l in s]; d = [val(l, "d1") for l in s]; g = (d[end] - d[1]) / (q[end] - q[1]); z = d[3]
    cx = 40000QE / (val(s[end], "xe") - val(s[3], "xe")); G = g / (QE / cx); bend = maximum(abs, d .- (d[1] .+ g .* (q .- q[1]))) / (d[end] - d[1]); nl = first(l for l in N if (l[2], l[3], l[4]) == c)
    f = Float64[]; v = Float64[]; for x in nl[5:end]; occursin(":", x) || continue; a, b = parse.(Float64, split(x, ":")); push!(f, a); push!(v, b); end
    w = [sinc(x * TA)^2 for x in f]; vn = sqrt(sum((v[i]^2 * w[i] + v[i+1]^2 * w[i+1]) / 2 * (f[i+1] - f[i]) for i in 1:length(f)-1))          # a window of 20 ns, from 1 Hz: slower drift goes with the zero
    ea = vn * cx / QE; er = sqrt(2 * 1.38e-23 * (273 + parse(Float64, c[3])) * cx) / QE; e = val(s[3], "iq") * parse(Float64, c[2]) * 1e12; worst = max(worst, hypot(ea, er)); en = max(en, e)
    pr(@sprintf("%-2s     %4s   %4s | %7.2f   %7.1f        %.2f   %7.2f   | %.2f           %6.2f                      %.2f      | %5.0f  %5.0f  %5.0f", c..., G, 1e9g, 100bend, 1e3z, val(s[3], "cm"), 1e3 * (val(s[3], "d2") - z), e, er, ea, hypot(ea, er))); end
m0 = [val(l, "d1") for l in T if l[2] == "tt_mm" && l[5] == "0"]; m4 = [val(l, "d1") for l in T if l[2] == "tt_mm" && l[5] == "40000"]; gm = m4 .- m0
pr(@sprintf("mismatch, %d samples: zero %.1f mV rms (largest %.1f), gain spread %.2f %% rms: both are taken out by the calibration of each cell", length(m0), 1e3std(m0), 1e3maximum(abs, m0), 100std(gm) / mean(gm))); # large signals and the energy of a whole cycle, from pd_int_range.txt
W = split.(readlines(joinpath(@__DIR__, "pd_int_range.txt"))); M = split.(readlines(joinpath(@__DIR__, "pd_int_max.txt"))); en = 0.0; Q0 = Inf; fitw = 0.0; pr("corner supply temp | output mV at -160, -80, 0, 80, 160 thousand electrons | Q0 of tanh(q / Q0)  deviation from it % | energy of a cycle pJ")
for c in unique((l[2], l[3], l[4]) for l in W)
    global en, Q0, fitw; s = sort([l for l in W if (l[2], l[3], l[4]) == c], by = l -> parse(Float64, l[5])); d = [val(l, "d1") for l in s] .* 1e3; o = (d .- reverse(d)) ./ 2; r = o[5] / o[4]; x = atanh(sqrt(max(2 / r - 1, 1e-6)))          # tanh 2x / tanh x = 2 / (1 + tanh^2 x)
    q = 80000 / x; A = o[4] / tanh(x); dv = maximum(abs, o .- A .* tanh.([-2, -1, 0, 1, 2] .* x)) / o[5]; e = val(s[3], "iq") * parse(Float64, c[2]) * 1e12; en = max(en, e); Q0 = min(Q0, q)
    for l in M; (l[2], l[3], l[4]) == c || continue; v = 1e3val(l, "d1") - d[3]; fitw = max(fitw, abs(v - A * tanh(parse(Float64, l[5]) / q)) / abs(v)); end
    pr(@sprintf("%-2s     %4s   %4s | %7.1f %7.1f %7.1f %7.1f %7.1f | %7.0f   %.2f | %.2f", c..., d..., q, 100dv, e)); end
G0 = mean(gm) / 40000; off = std(m0) / G0; pr(@sprintf("worst corner: %.0f electrons of noise, %.2f pJ per reading, Q0 %.0f electrons; zero offset %.0f electrons rms", worst, en, Q0, off))
pr(@sprintf("at 320 thousand electrons, %d runs: the fitted curve is off by at most %.1f %%", length(M), 100fitw))
close(io); write(joinpath(@__DIR__, "..", "out", "fdtd", "integrator.txt"), @sprintf("%.0f %.3f %.0f %.0f\n", worst, en, Q0, off))
