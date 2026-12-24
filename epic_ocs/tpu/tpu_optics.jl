# From the FDTD tables (out/fdtd) to numbers of the system: switch cell, light paths, power budget, optical multiplier.   julia tpu_optics.jl
# Writes out/fdtd/optics.json (read by the trace), optical_table.txt (read by optical_mul8.v) and optics_summary.txt.
using Printf, Random, Statistics
const F = joinpath(@__DIR__, "..", "out", "fdtd"); tab(n) = [split(l, '\t') for l in readlines(joinpath(F, n * ".txt"))][2:end]; dB(x) = 10log10(max(x, 1e-12)); io = open(joinpath(F, "optics_summary.txt"), "w"); pr(a...) = (println(a...); println(io, a...))
key(r) = Tuple(parse.(Float64, r[3:8])); amp(r) = (sqrt(parse(Float64, r[9])), sqrt(parse(Float64, r[10])) * cis(-deg2rad(parse(Float64, r[11]))))
C = Dict((r[2], key(r)) => amp(r) for r in [tab("corner"); tab("ler")]); NOM = (0.0, 0.0, 0.0, 1.31, 0.0, 0.0)
"Cell: splitter, arm phases +-phi/2, combiner (its second column is the mirror image; for rough edges another sample). Powers up and down for one input, unit power."
function cell(s, m1, m2, phi); a, b = s; x, y = a * cis(phi / 2), b * cis(-phi / 2); (abs2(m1[1] * x + m2[2] * y), abs2(m1[2] * x + m2[1] * y)); end
function quality(s, m1, m2; lam = 1.31, err = 0.0)                                 # drive set at 1.31 um (phase scales as 1 / lambda); err: extra arm phase
    u, d = cell(s, m1, m2, -π / 2 * 1.31 / lam + err), cell(s, m1, m2, π / 2 * 1.31 / lam + err); on = min(maximum(u), maximum(d)); (loss = -dB(on), ext = min(abs(dB(u[1] / u[2])), abs(dB(d[1] / d[2]))))
end
Q = Dict(k[2] => quality(C[("1x2", k[2])], C[("2x2", k[2])], C[("2x2", k[2])]; lam = k[2][4]) for k in keys(C) if k[1] == "1x2" && k[2][5] == 0)
pr("switch cell from the FDTD couplers (loss of the lit output, extinction of the dark one)"); for (k, q) in sort(collect(Q); by = first); @printf(io, "  dw %+.0f nm dt %+.0f nm dT %+.0f K lambda %.3f um: loss %.3f dB extinction %.1f dB\n", 1e3k[1], 1e3k[2], k[3], k[4], q.loss, q.ext); end
G = [parse.(Float64, r) for r in tab("guide")]; rng = MersenneTwister(1); LER = Dict{Float64,Any}()
gp(s) = begin v = [g[4] for g in G if g[1] ≈ 0.004]; std(v; mean = 0.0) / 0.004 * s / sqrt(60.0) end      # rad per sqrt(um) for a guide at edge roughness s
gl(s) = mean(g[3] / g[1]^2 for g in G) * s^2                                                                  # dB / cm, proportional to sigma^2
for s in (0.001, 0.002, 0.004)
    q = [quality(C[("1x2", (0.0, 0.0, 0.0, 1.31, s, a))], C[("2x2", (0.0, 0.0, 0.0, 1.31, s, b))], C[("2x2", (0.0, 0.0, 0.0, 1.31, s, mod1(b + 1, 8)))]) for a in 1.0:8.0 for b in 1.0:8.0]; ph = gp(s) * sqrt(2 * 2550.0)
    qe = [quality(C[("1x2", NOM)], C[("2x2", NOM)], C[("2x2", NOM)]; err = ph * randn(rng)) for _ in 1:2000]; LER[s] = (loss = maximum(x.loss for x in q), ext = minimum(x.ext for x in q), arm = ph, ext_arm = quantile([x.ext for x in qe], 0.05), guide = gl(s))
    pr(@sprintf("edge roughness %.0f nm rms, 50 nm long: couplers worst loss %.3f dB, worst extinction %.1f dB (64 pairs); arms of 2.55 mm: phase error %.3f rad rms, extinction then above %.1f dB in 95 %% of cells without bias trim; guide loss %.2f dB/cm", 1e3s, LER[s].loss, LER[s].ext, ph, LER[s].ext_arm, gl(s))); end
xj = joinpath(F, "crossing.json"); XL = isfile(xj) ? parse(Float64, match(r"\"loss_dB\": ([\d.]+)", read(xj, String))[1]) : 0.128; cl = Q[NOM].loss; worstcell = maximum(q.loss for q in values(Q))
pr(@sprintf("nominal cell loss %.3f dB, worst corner %.3f dB; crossing %.3f dB (plain crossing 0.416 dB)", cl, worstcell, XL))
# ---------------------------------------------------------------- wavelength filters of a port: coupler S-matrices at the four lines, arms of unequal length, each filter tuned once
using MetaFD; include(joinpath(pkgdir(MetaFD), "src", "fdtd2d_te.jl")); include(joinpath(pkgdir(MetaFD), "src", "pic2d.jl"))
sinN(l) = sqrt(1 + 3.0249l^2 / (l^2 - 0.1353406^2) + 40314l^2 / (l^2 - 1239.842^2)); sio2(l) = sqrt(1 + 0.6961663l^2 / (l^2 - 0.0684043^2) + 0.4079426l^2 / (l^2 - 0.1162414^2) + 0.8974794l^2 / (l^2 - 9.896161^2))
neff(l; dw = 0.0) = pic_slab_mode(pic_slab_mode(sinN(l), sio2(l), 0.4, l; pol = :E).neff, sio2(l), 1.0 + dw, l; pol = :H).neff; LS = (1.271, 1.291, 1.31, 1.331)
ngrp = neff(1.3) - 1.3 * (neff(1.301) - neff(1.299)) / 0.002; nm_(l) = C[("1x2", (0.0, 0.0, 0.0, l, 0.0, 0.0))], C[("2x2", (0.0, 0.0, 0.0, l, 0.0, 0.0))]
filt(l, dl, tune) = (x = nm_(l); cell(x[1], x[2], x[2], 2π * neff(l == 1.31 ? 1.311 : l) * dl / l + tune)); d1 = 1.301^2 / (2 * 2.03 * 0.02)
best(goal) = argmax(goal, 0:0.01:2π); t1 = best(t -> minimum(iseven(i) ? filt(LS[i], d1, t)[1] : filt(LS[i], d1, t)[2] for i in 1:4)); w1 = [filt(l, d1, t1) for l in LS]
t2 = best(t -> min(filt(LS[2], d1 / 2, t)[1], filt(LS[4], d1 / 2, t)[2])); t3 = best(t -> min(filt(LS[1], d1 / 2, t)[1], filt(LS[3], d1 / 2, t)[2])); thru(i, ch) = (up1 = iseven(ch); a = w1[i][up1 ? 1 : 2]; b = filt(LS[i], d1 / 2, up1 ? t2 : t3); a * b[ch <= 2 ? 1 : 2])
pr(@sprintf("wavelength filters (one 1 x 4 tree, group index %.3f, arm differences %.2f and %.2f um): loss of the four lines %s dB, largest light of another line %.1f dB; a width error of 30 nm shifts the arms by %.2f rad, taken out by the tuning strip", ngrp, d1, d1 / 2,
    join((@sprintf("%.2f", -dB(thru(i, i))) for i in 1:4), " "), maximum(dB(thru(i, ch) / thru(ch, ch)) for i in 1:4 for ch in 1:4 if i != ch), 2π * (neff(1.31; dw = 0.03) - neff(1.31)) * d1 / 1.31))
# ---------------------------------------------------------------- optical multiplier: 4 bit amplitudes, balanced interference, b chopped
m = C[("2x2", NOM)]; S = [m[1] m[2]; m[2] m[1]]; h = 6.62607015e-34 * 299792458 / 1.31e-6; DAC = 1023
enc(a) = sin(round(asin(a / 15) / (π / 2) * DAC) / DAC * π / 2)                                                # the modulator is set by a 10 bit code
prod_(S, a, b; d = 0.0) = begin f(s) = (v = S * [enc(a), s * im * cis(d) * enc(b)]; abs2(v[1]) - abs2(v[2])); (f(1) - f(-1)) end
g = prod_(S, 15, 15) / 225; T = [prod_(S, a, b) / g for a in 0:15 for b in 0:15]; res = maximum(abs(T[16a+b+1] - a * b) for a in 0:15 for b in 0:15)
P0 = 200e-6; eta = 0.9; tint = 9e-9; q = 1.602e-19; ip = P0 * eta; shot = sqrt(2 * q * ip * (1 / (2tint)) * 2); th = 2e-12 * sqrt(1 / (2tint)) * sqrt(2); noise = hypot(shot, th) / abs(prod_(S, 15, 15) * P0 / 2 * eta) * 225                 # 200 uW at the coupler, receiver 2 pA/sqrt(Hz), two readings
using_erfc(x) = (t = 1 / (1 + 0.3275911x); t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429)))) * exp(-x^2)); per = using_erfc((0.5 - res) / noise / sqrt(2))
pr(@sprintf("optical 4 x 4 bit product: largest deviation %.3f of one unit (limit 0.5; 10 bit modulator codes), noise %.4f units rms at 200 uW and 9 ns (shot %.2g A, receiver %.2g A), wrong reading %.1e", res, noise, shot, th, per))
for (n, k) in (("+98 K", (0.0, 0.0, 98.0, 1.31, 0.0, 0.0)), ("-67 K", (0.0, 0.0, -67.0, 1.31, 0.0, 0.0)), ("width +30 nm", (0.03, 0.0, 0.0, 1.31, 0.0, 0.0)), ("width -30 nm", (-0.03, 0.0, 0.0, 1.31, 0.0, 0.0)))
    c = C[("2x2", k)]; Sk = [c[1] c[2]; c[2] c[1]]; e = maximum(abs(prod_(Sk, a, b) / g - a * b) for a in 0:15 for b in 0:15); gk = prod_(Sk, 15, 15) / 225; e2 = maximum(abs(prod_(Sk, a, b) / gk - a * b) for a in 0:15 for b in 0:15); pr(@sprintf("   %s: deviation %.3f with the gain set at nominal, %.3f after setting the gain again", n, e, e2)); end
dph = acos(1 - (0.5 - 4noise - res) / 225); pr(@sprintf("   phase between the two inputs may drift by %.3f rad before a product rounds wrongly (kept by a bias loop)", dph))
light = 4 * P0 * 2 * tint; pr(@sprintf("   light per BF16 multiplication at the couplers: %.1f pJ (4 cells x 200 uW x 18 ns); plus 16 modulator codes and 4 readings of 8 bits, whose converters are not designed here", 1e12light))
nz(P) = hypot(sqrt(2q * P * eta / tint), 2e-12 / sqrt(tint)) / abs(prod_(S, 15, 15) * P / 2 * eta) * 225; need(sg) = (P = 1e-9; while nz(P) > sg; P *= 1.02; end; P)
pr("   light needed per multiplication (4 cells, two half clocks), by the error that is allowed:"); for (n, sg) in (("exact product, 6 sigma", (0.5 - res) / 6), ("1 unit of 225 rms", 1.0), ("4 units rms (about 6 bits)", 4.0), ("16 units rms (about 4 bits)", 16.0)); pr(@sprintf("      %-28s %8.3f uW per cell  %8.4f pJ", n, 1e6need(sg), 1e12 * 8 * need(sg) * tint)); end
pr("   for comparison an 8 x 8 bit CMOS multiplier: 0.2 pJ at 45 nm and 0.9 V (Horowitz, ISSCC 2014), about 2.3 pJ scaled to 130 nm and 1.8 V (capacitance x 2.9, voltage squared x 4): estimate, not measured")
write(joinpath(F, "optical_table.txt"), string(noise, "\n", join(T, "\n"), "\n")); write(joinpath(F, "optics.json"), string("{", join((string('"', k, "\": ", v) for (k, v) in ("cell_loss_dB" => cl, "cell_worst_dB" => worstcell, "crossing_dB" => XL, "photon_J" => h, "noise_units" => noise, "deviation_units" => res)), ", "), "}\n"))
close(io)
