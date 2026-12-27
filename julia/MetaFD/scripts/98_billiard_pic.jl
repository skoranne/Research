# The chip around the billiard cavity, stage 3 (src/billiard_pic.jl): parts, layout data, link budget, corners, copies of the cavity, gain layer, digital part.
#   julia -t auto --project=. scripts/98_billiard_pic.jl spec|parts|fine|hybrid|tolerance|heater|budget|corners|walls|devices|layer|rtl|tex
# Order: walls (needs the cache of 97_billiard_wave.jl ports), spec, then billiard_pic/gen_billiard.py (layout), then budget (needs parts and the layout), corners (needs the cache of 97_billiard_wave.jl ports and budget), tex.
# With 6 threads: parts 4 min, fine (hybrid on a finer grid) 10, devices 15, the others below 1. Writes results/billiard/pic_<section>.txt and keys_pic_<section>.toml.
ENV["GKSwstype"] = "100"
using MetaFD, Printf, TOML, Random, Statistics, LinearAlgebra, JLD2
for f in ("fdtd2d_te.jl", "pic2d.jl", "pic_trans.jl", "pic_thermal.jl", "billiard.jl", "billiard_wave.jl", "billiard_pic.jl", "billiard_pic3d.jl"); include(joinpath(@__DIR__, "..", "src", f)); end
const OUT = mkpath(joinpath(@__DIR__, "..", "results", "billiard")); const ROOT = joinpath(@__DIR__, "..", "..", ".."); const PIC = joinpath(ROOT, "billiard_pic"); const TEX = joinpath(ROOT, "LaTeX")
function section(f, name)
    t0 = time(); io = IOBuffer(); K = Dict{String, Any}(); f((a...) -> (println(io, a...); println(a...); flush(stdout)), K)
    write(joinpath(OUT, "pic_$name.txt"), "# $name\n" * String(take!(io))); open(o -> TOML.print(o, K; sorted = true), joinpath(OUT, "keys_pic_$name.toml"), "w"); println(@sprintf("[%s: %.0f s]", name, time() - t0))
end
keysof(n) = TOML.parsefile(joinpath(OUT, "keys_$n.toml")); dB(x) = -10log10(x)
const SIDE = 30.0; const NEFF = 1.726; const OM = 2π / (BP.lam / NEFF / SIDE); const FEEDS = [BWPort(k + 0.22, BP.port / SIDE) for k in 0:5]; const READS = [[BWPort(k + 0.78, BP.port / SIDE) for k in 0:5]; [BWPort(k + 0.40, BP.port / SIDE) for k in (0, 1, 3, 4)]]

"Numbers for the layout generator."
spec() = section("spec") do say, K
    t = bl_regular(6, 0.76); rot(x, y) = (cosd(-120) * x - sind(-120) * y, sind(-120) * x + cosd(-120) * y); V = [(t.vx[k], t.vy[k]) for k in 1:6]
    port(P, nm) = (k = floor(Int, P.s); s = P.s - k; (a, b) = (V[k+1], V[mod(k + 1, 6)+1]); x = a .+ s .* (b .- a); m = (a .+ b) ./ 2; "{\"name\":\"$nm\",\"x\":$(x[1]),\"y\":$(x[2]),\"normal\":$(round(atand(m[2], m[1]); digits = 6))}")
    nm = [["F$k" for k in 0:5]; ["R$(k)b" for k in 0:5]; ["R$(k)a" for k in (0, 1, 3, 4)]]; lst(v) = "[" * join(v, ",") * "]"; box(k) = (e = bp_ends(k); "\"$k\":{\"W\":$(BP[k].W),\"L\":$(BP[k].L),\"ins\":$(lst(e[1])),\"outs\":$(lst(e[2]))}")
    write(joinpath(PIC, "spec.json"), """{"format":"billiard-pic-spec/1","source":"julia/MetaFD/scripts/98_billiard_pic.jl spec",
"guide":{"width":$(BP.wg),"access_width":$(BP.wa),"taper":$(BP.Lt),"bend_radius":$(BP.R)},
"cavity":{"side":$SIDE,"disc":$(0.76SIDE),"wall":$(BP.wall),"port":$(BP.port),"taper":$(BP.taper),"vertices":$(lst(["[$(v[1]),$(v[2])]" for v in V])),
"ports":[$(join(port.([FEEDS; READS], nm), ",\n"))]},
"parts":{$(join(box.((:split6, :split10, :split2, :coupler, :hybrid)), ",\n")),
"crossing":{"centre":$(BP.cross.wc),"box":$(BP.cross.Lb),"taper":$(BP.cross.Lt)},"photodiode":{"length":$(BP.pd.L),"width":$(BP.pd.W)}}}
"""); say("wrote billiard_pic/spec.json: 6 feeds, 10 readings, 5 kinds of boxes")
end

"FDTD of one box: loss of every input, spread, reflection."
box(k; h = 0.03) = (e = bp_ends(k); bp_mmi(BP[k].W, BP[k].L, e...; h))
parts() = section("parts") do say, K
    say(@sprintf("Top-view model, E normal to the chip: core index %.4f, guide %.2f um, oxide %.3f. Loss out of the plane is not in it: losses are lower bounds.", bp_neff(), BP.wg, bp_ox())); K["neff"] = bp_neff(); K["nguide"] = pic_slab_mode(bp_neff(), bp_ox(), BP.wg, BP.lam; pol = :E).neff
    for (k, hs) in ((:split2, (0.03, 0.02)), (:split6, (0.03, 0.02)), (:split10, (0.03,)), (:coupler, (0.03, 0.02))), h in hs
        q = box(k; h); s = abs2.(q.S); l = maximum(dB(sum(s[:, j])) for j in axes(s, 2)); d = maximum(dB(minimum(s[:, j]) / maximum(s[:, j])) for j in axes(s, 2)); w = maximum(dB(minimum(s[:, j]) * size(s, 1)) for j in axes(s, 2))
        say(@sprintf("  %-8s step %.3f um: loss %.2f dB, strongest over weakest output %.2f dB, reflection %.0f dB, field left %.0e", k, h, l, d, -dB(maximum(q.R)), q.residual)); h == 0.03 || (K["$(k)_fine"] = l; K["$(k)_spread_fine"] = d); h == 0.03 && (K["$k"] = l; K["$(k)_spread"] = d; K["$(k)_worst"] = w; K["$(k)_back"] = -dB(maximum(q.R)))
    end
    for h in (0.03, 0.02); b = dB(bp_bend(BP.R; h)); x = bp_crossing(BP.cross.wc, BP.cross.Lt; BP.cross.Lb, h); p = bp_port(; w = BP.port, h); say(@sprintf("  step %.3f um: 90-degree bend %.3f dB; crossing %.3f dB, side arm %.0f dB, back %.0f dB; opening in the wall: reflection %.4f, overlap with the assumed port mode %.3f", h, b, dB(x.through), -dB(x.side), -dB(x.back), p.back, p.overlap))
        e = h == 0.03 ? "" : "_fine"; K["bend$e"] = b; K["cross$e"] = dB(x.through); K["side$e"] = -dB(x.side); K["port_back$e"] = p.back; K["port_overlap"] = p.overlap; end
end
function hyb(h, say, K); q = box(:hybrid; h); f = bp_hybrid(q.S); p = abs2.(q.S[:, 2]); say(@sprintf("  hybrid, step %.3f um: loss %.2f / %.2f dB (signal / reference), quadratures %.1f degrees from 90, gain ratio %.3f, reference left after subtraction %.3f / %.3f, efficiency %.3f, reflection %.0f dB", h, f.loss_dB..., f.angle, f.ratio, f.cm..., f.efficiency, -dB(maximum(q.R))))
    K["loss"] = f.loss_dB; K["angle"] = f.angle; K["ratio"] = f.ratio; K["cm"] = f.cm; K["eff"] = f.efficiency; K["pairs"] = [p[1] + p[4], p[2] + p[3]] ./ sum(p); end
hybrid() = section("hybrid") do say, K; hyb(0.03, say, K); end
fine() = section("fine") do say, K; hyb(0.022, say, K); end
"Error of the width, temperature and wavelength for the boxes, by mode propagation (radiation and tapers not included)."
tolerance() = section("tolerance") do say, K
    say("Mode propagation. dw: width of all guides and boxes; loss and spread of the splitters, angle error and reference residue of the hybrid")
    for (nm, dw, T, l) in (("nominal", 0.0, 25.0, 0.94), ("dw+20", 0.02, 25.0, 0.94), ("dw-20", -0.02, 25.0, 0.94), ("-40 C", 0.0, -40.0, 0.94), ("125 C", 0.0, 125.0, 0.94), ("+7 nm", 0.0, 25.0, 0.947), ("-4.6 nm", 0.0, 25.0, 0.9354))
        S(k) = (e = bp_ends(k); bp_mmi_map(BP[k].W + dw, [BP[k].L + dw], e...; wa = BP.wa + dw, n1 = bp_neff(l, T), n2 = bp_ox(T), lam = l)[:, :, 1]); a = bp_split(S(:split6)[:, 1]); b = bp_split(S(:split10)[:, 1]); h = bp_hybrid(S(:hybrid)); K[nm] = [a..., b..., maximum(h.loss_dB), h.angle, h.ratio, maximum(abs, h.cm)]
        say(@sprintf("  %-8s 1x6 %.2f dB, %.2f dB; 1x10 %.2f dB, %.2f dB; hybrid %.2f dB, %.1f degrees, ratio %.3f, residue %.3f", nm, K[nm]...)); end
end
heater() = section("heater") do say, K
    L = 500.0; dn = (pic_slab_mode(bp_neff(BP.lam, 75.0), bp_ox(75.0), BP.wg, BP.lam; pol = :E).neff - pic_slab_mode(bp_neff(BP.lam, 25.0), bp_ox(25.0), BP.wg, BP.lam; pol = :E).neff) / 50; K["dndT"] = dn; K["dT"] = BP.lam / 2L / dn
    for h in (0.1, 0.05); q = thermal_phase_shifter(; w_core = BP.wg, t_core = BP.t, t_box = 2.0, t_clad = 1.5, w_heat = 3.0, h, lam = BP.lam, dndT = dn, k_si = 30.0, c_si = 2.0e6, dt = 0.2e-6, t_end = 60e-6); K["P"] = q.P_pi_mW; K["tau"] = q.tau_us; K["leak"] = q.leak
        say(@sprintf("  step %.2f um: %.1f mW for pi, time constant %.1f us, temperature 25 um beside the guide %.4f of the guide's", h, q.P_pi_mW, q.tau_us, q.leak)); end
    say(@sprintf("  mode index changes by %.2e per K: a shifter of %.0f um needs %.0f K for pi and %.0f K for a full turn", dn, L, K["dT"], 2K["dT"]))
end

# ------------------------------------------------------------------ budget. Assumed: laser power in the guide, guide loss, converter and amplifier figures
const AS = (laser = 10e-3, dBcm = 1.0, Rf = 5e3, C = 150e-15, gm = 10e-3, B = 5e8, rin = 1e-14, Id = 1e-9, qe = 0.9, frames = 5e8, depth = 3.0, tx = 3.0, wall = 0.25, tia = 5e-3, adc = 3e-3)
resp(l, T) = l / 1.239841984 * AS.qe * (1 - exp(-bp_si(l, T) * BP.pd.L * 1e-4))
"Random mode at temperature `T`: quantum over classical noise with reference power `P` per diode, min-entropy per symbol given the classical noise."
function dark(P, cm, r; l = BP.lam, T = 25.0); q = bp_receiver(; P, R = resp(l, T), T, AS.Id, AS.Rf, AS.C, AS.gm, AS.B, AS.rin, cm); (q, -log2(bp_guess_noise(1.0, 1 / q.clear; A = [1.0 0; 0 r]))); end
"Figures of the parts for the budget: the two-dimensional ones, replaced by those of the three-dimensional runs (99_billiard_pic3d.jl), which contain the light lost out of the plane."
function chip()
    p = keysof("pic_parts"); h = keysof("pic_hybrid"); t(n) = keysof("pic3d_$n"); for (k, n) in (("bend", "bend"), ("cross", "crossing")); p[k] = t(n)["loss"]; end
    for (k, ni) in (("split2", 1), ("split6", 1), ("split10", 1), ("coupler", 2)); s = reshape(t(k)["outputs"], :, ni); p[k] = maximum(dB(sum(c)) for c in eachcol(s)); p["$(k)_spread"] = maximum(dB(minimum(c) / maximum(c)) for c in eachcol(s)); p["$(k)_worst"] = maximum(dB(minimum(c) * length(c)) for c in eachcol(s)); end
    p["port_overlap"] *= t("port")["guided"]; for k in ("loss", "angle", "ratio", "cm", "eff", "pairs"); h[k] = t("hybrid")[k]; end; (p, h)
end
budget() = section("budget") do say, K
    p, h = chip(); say("Losses of the parts from the three-dimensional runs"); J = TOML.parsefile(joinpath(PIC, "out", "billiard.toml")); path(n) = (q = J["paths"][n]; q["length"] / 1e4 * AS.dBcm + q["bends"] * p["bend"] + q["crossings"] * p["cross"]); K["area"] = J["area_mm2"]; K["die"] = J["die_mm"]; K["crossings"] = length(J["crossings"]); K["pads"] = J["pads"]
    front = path("laser") + p["split2"] + path("arm1") + p["coupler"]; ref = [front + path("reference") + p["split10_worst"] + path("L$i") + h["loss"][2] for i in 1:10]; K["ref_dB"] = collect(extrema(ref)); Pd = AS.laser * 10^(-maximum(ref) / 10) / 40; K["diode_uW"] = 1e6Pd
    say(@sprintf("Laser %.0f mW in the guide (assumed), guide loss %.1f dB/cm (assumed). Reference path to the diodes, without the division by 40: %.2f to %.2f dB; weakest: %.0f uW on each diode", 1e3AS.laser, AS.dBcm, K["ref_dB"]..., 1e6Pd))
    sig = [front + path("signal") + p["split6_worst"] + path(n) + dB(p["port_overlap"]) for n in J["feeds"]]; rd = [dB(p["port_overlap"]) + path(n) + h["loss"][1] for n in J["rows"]]; d = load(joinpath(OUT, "cache_ports.jld2")); K["sig_dB"] = collect(extrema(sig)); K["read_dB"] = collect(extrema(rd)); W = d["P"][7:16, :] ./ d["Ein"]; K["cavity"] = mean(W)
    K["cavity"] *= keysof("pic_walls")["power"]; N = AS.laser * 0.01 * mean(10 .^ (-sig ./ 10)) * K["cavity"] * mean(10 .^ (-rd ./ 10)) / AS.B / (6.62607015e-34 * 2.99792458e8 / (BP.lam * 1e-6)); K["photons1"] = N; say(@sprintf("Challenge path %.1f to %.1f dB, reading path %.1f to %.1f dB, share of one feed's light in one reading %.4f: with 1 %% of the laser as challenge a reading gets %.0f photons per frame", K["sig_dB"]..., K["read_dB"]..., K["cavity"], N))
    q, H = dark(Pd, maximum(abs, h["cm"]), sqrt(h["pairs"][2] / h["pairs"][1])); K["R"] = resp(BP.lam, 25.0); K["shot"] = q.shot; K["share"] = [q.dark, q.thermal, q.excess] ./ q.shot; K["clear_dB"] = 10log10(q.clear); K["H"] = H; K["current_uA"] = 1e6q.current
    say(@sprintf("Responsivity %.2f A/W, %.0f uA per diode. Shot noise over all other noise: %.1f dB (dark current %.1e, amplifier %.3f, laser intensity noise %.3f of the shot noise)", K["R"], K["current_uA"], K["clear_dB"], K["share"]...))
    th = asind(sqrt(max(0, 1 - (1.62 / 3.61)^2))); K["bulk"] = 1 - exp(-183e-4 * AS.depth / sind(th)); K["Hbulk"] = dark(Pd * K["bulk"] / (1 - exp(-183 * BP.pd.L * 1e-4)), maximum(abs, h["cm"]), 1.0)[2]; say(@sprintf("  the light must stay in the silicon of the diode (silicon on oxide): in bulk silicon it leaves the guide downwards at %.0f degrees and only %.0f %% is absorbed in the upper %.0f um, which leaves %.2f bits", th, 100K["bulk"], AS.depth, K["Hbulk"]))
    say(@sprintf("Entropy given all classical noise: %.2f of 4 bits per symbol; perfect receiver 4; ten readings at %.0f million frames/s: %.1f Gbit/s before hashing", H, AS.frames / 1e6, 10H * AS.frames / 1e9)); K["rate"] = 10H * AS.frames / 1e9; K["frames256"] = ceil(Int, 320 / 10H); say("  frames for a 256-bit seed (320 bits of min-entropy in, SP 800-90B 3.1.5.1.2): $(K["frames256"])")
    r = 10^(p["coupler_spread"] / 20); ext = (r - 1)^2 / 2(r^2 + 1); K["ext_dB"] = dB(ext); K["leak"] = N / 0.01 * ext; vc = 1 / q.clear; lk(n) = max(0.0, -log2(mean(bp_guess_noise(1.0, vc; e0 = sqrt(n) * cis(2π * (j + 0.3) / 40), v0 = 1 + vc, n = 200) for j in 0:4))); K["Hleak"] = [lk(K["leak"]), lk(1.0), lk(0.1), lk(0.01)]
    say(@sprintf("  the tap cannot switch the challenge off: its coupler leaves %.0f dB, that is %.0f photons per reading; known to an attacker and not subtracted they leave %.2f bits. Offset left after subtraction, equal to 1, 0.1, 0.01 photons: %.2f, %.2f, %.2f bits", -K["ext_dB"], K["leak"], K["Hleak"]...))
    K["adc"] = [-log2(maximum(bp_adc(b, 2.0^(b - 3)))) for b in (4, 6, 8, 10)]; say(@sprintf("  converters of 4, 6, 8, 10 bits with one sigma at a quarter of full scale: %.2f, %.2f, %.2f, %.2f bits per symbol (ties on the sector edges)", K["adc"]...)); K["Hmin"] = 2.0; k = bp_health(2.0); K["rep"] = k.repeat; K["prop"] = k.proportion
    say("  health tests for a claimed 2 bits per symbol and one false alarm in 2^20: repetition $(k.repeat), proportion $(k.proportion) of 512"); m = 1e3 .* (AS.laser * 10^(AS.tx / 10) / AS.wall, 20AS.tia, 20AS.adc); K["mW"] = collect(m); K["pJ"] = sum(m) / K["rate"]
    say(@sprintf("Power (assumed figures): laser %.0f mW (%.0f dB to the guide, %.0f %% efficiency), 20 amplifiers %.0f mW, 20 converters %.0f mW; together %.0f mW, %.1f pJ per bit of min-entropy, without hash", m[1], AS.tx, 100AS.wall, m[2], m[3], sum(m), K["pJ"]))
end

# ------------------------------------------------------------------ corners
"Transfer matrix of the cavity at the carrier om (1 + d) with extra loss g per side, from the cached pulse responses."
function at(R, d, g = 0.0); n = length(R.x); w = [cis(-OM * (1 + d) * (i - 1) * R.dt) for i in 1:n]; X = sum(w .* R.x); e = [exp(-g / 2 * (i - 1) * R.dt) for i in 1:n] .* w ./ X; ComplexF64[sum(e[i] * R.Y[i, 6+p, f] for i in 1:n) for p in 1:10, f in 1:6]; end
"Share of equal symbols and mean similarity of the frames of two matrices for the same random challenges; ring limits and gains stay those of `a`."
function agree(a, b; n = 4000, rng = Xoshiro(5)); s = [1 / norm(a[p, :]) for p in 1:10]; c = [cispi(2rand(rng, 0:255) / 256) for _ in 1:6, _ in 1:n]; x = s .* (a * c); y = s .* (b * c); φ = angle(sum(conj.(x) .* y)); y .*= cis(-φ); (mean(bl_apsk(u, 2, 8) == bl_apsk(v, 2, 8) for (u, v) in zip(x, y)), abs(dot(a, b)) / norm(a) / norm(b)); end
corners() = section("corners") do say, K
    d = load(joinpath(OUT, "cache_ports.jld2")); g3 = keysof("pic_walls")["g"]; R = (Y = d["Y"] .* exp.(-g3 / 2 .* (0:size(d["Y"], 1)-1) .* d["dt"]), x = d["x"], dt = d["dt"]); b = keysof("pic_budget"); h = chip()[2]; tol = keysof("pic_tolerance"); a = at(R, 0.0); lw = (keysof("ports")["loss"] + g3) / OM; K["lw_rel"] = lw; k0 = bp_neff() / BP.lam
    loss(T) = (1 - bl_reflect(NEFF, bp_copper(BP.lam, 1 + 0.0039 * (T - 25)), :E)) / bl_mean_path(bl_regular(6, 0.76)); shift(l, T; t = BP.t, da = 0.0) = bp_neff(l, T; t) / l / k0 * (1 + 2.6e-6 * (T - 25)) * (1 + da) - 1
    say("Temperature. Laser free: 0.07 nm/K (assumed); locked: 940 nm. Shift in line widths, similarity of the transfer matrix to 25 C, equal symbols for equal challenges (chance: 0.0625), then the random mode: quantum over classical noise, bits per symbol")
    for T in (-40.0, 0.0, 25.0, 85.0, 125.0)
        l = BP.lam + 0.07e-3 * (T - 25); g = loss(T) - loss(25.0); u = shift(l, T); v = shift(BP.lam, T); fa, fs = agree(a, at(R, u, g)); la, ls = agree(a, at(R, v, g)); cm = max(maximum(abs, h["cm"]), T < 0 ? tol["-40 C"][8] : T > 100 ? tol["125 C"][8] : 0.0); q, H = dark(b["diode_uW"] * 1e-6, cm, sqrt(h["pairs"][2] / h["pairs"][1]); l, T)
        K["T$(Int(T))"] = [u / lw, fs, fa, v / lw, ls, la, 10log10(q.clear), H, g]; say(@sprintf("  %4.0f C: free %+5.2f, %.2f, %.2f | locked %+5.2f, %.2f, %.2f | %.1f dB, %.2f bits; copper loss %+.3f per side", T, K["T$(Int(T))"]...)); end
    say("Wavelength error at 25 C that keeps 90 % and 50 % of the symbols: "); f(x) = agree(a, at(R, x))[1]; z(c) = (lo = 0.0; hi = 2lw; for _ in 1:14; m = (lo + hi) / 2; f(m) > c ? (lo = m) : (hi = m); end; lo); ng = 2.083; K["tol90_GHz"] = z(0.9) * NEFF / ng * 299792.458 / BP.lam; K["tol50_GHz"] = z(0.5) * NEFF / ng * 299792.458 / BP.lam; K["tol90_K"] = z(0.9) / ((shift(BP.lam, 35.0)) / 10); say(@sprintf("  %.1f and %.0f GHz; at a fixed wavelength 90 %% is kept within %.1f K", K["tol90_GHz"], K["tol50_GHz"], K["tol90_K"]))
    say("Process, laser at 940 nm: film thickness, all lengths of the cavity scaled"); for (nm, t, da) in (("film +1 nm", 0.301, 0.0), ("film +5 nm", 0.305, 0.0), ("film -5 nm", 0.295, 0.0), ("size +10 nm", 0.30, 0.01 / SIDE)); u = shift(BP.lam, 25.0; t, da); x = agree(a, at(R, u)); K[nm] = [u / lw, x[2], x[1]]; say(@sprintf("  %-11s: %+.2f line widths, similarity %.2f, equal symbols %.2f", nm, K[nm]...)); end
end
"The walls in three dimensions: reflectance of the film mode at a copper wall that ends above the film, and what it does to the cavity (extra loss, the same for all directions, on the cached responses)."
walls() = section("walls") do say, K
    nm = bl_metal_n(:Cu, BP.lam); F(d) = (c = cosd(d); q = sqrt(nm^2 - (NEFF * sind(d))^2); abs2((NEFF * c - q) / (NEFF * c + q))); R(d, z) = bp3_wall_exact(; deg = d, zmetal = BP.t / 2 + z).R; zs = [Inf, 0.5, 0.3, 0.1, 0.0]; K["deg"] = [0.0, 15.0, 30.0, 45.0, 55.0, 60.0, 70.0, 80.0]
    K["fresnel"] = F.(K["deg"]); K["R"] = [R(d, Inf) for d in K["deg"]]; K["R01"] = [R(d, 0.1) for d in K["deg"]]; say("Film mode at a copper wall, degrees from the normal: Fresnel with the film index | wall that never ends | wall that ends 0.1 um above and below the film"); for (i, d) in enumerate(K["deg"]); say(@sprintf("  %3.0f: %.3f | %.3f | %.3f", d, K["fresnel"][i], K["R"][i], K["R01"][i])); end
    m = 32; a = [asind((i - 0.5) / m) for i in 1:m]; K["mean_fresnel"] = bl_reflect(NEFF, nm, :E); K["height"] = [0.5, 0.3, 0.1, 0.0]; K["mean"] = [mean(R(d, z) for d in a) for z in zs]; sp = real(sqrt(nm^2 * bp_ox()^2 / (nm^2 + bp_ox()^2))); K["spp_deg"] = asind(sp / NEFF)
    say(@sprintf("Mean over the directions of a chaotic cavity: Fresnel %.4f; wall without end %.4f; ending 0.5, 0.3, 0.1, 0 um above the film: %.4f, %.4f, %.4f, %.4f. Oxide takes light up to %.0f degrees, the surface wave of the copper (index %.3f) at %.0f", K["mean_fresnel"], K["mean"]..., asind(bp_ox() / NEFF), sp, K["spp_deg"]))
    pw = 16BP.port / SIDE / (t0 = bl_regular(6, 0.76); t0.per + 2π * t0.r); K["Nc_fresnel"] = 1 / (1 - K["mean_fresnel"] + pw); K["Nc"] = 1 / (1 - K["mean"][1] + pw); K["film"] = [0.2, 0.3, 0.4, 0.5, 0.6]; K["film_mean"] = [mean(bp3_wall_exact(; deg = d, t).R for d in a) for t in K["film"]]; K["film_Nc"] = [1 / (1 - x + pw) for x in K["film_mean"]]
    say(@sprintf("Collisions from the mean reflectance and the ports: %.1f instead of %.1f", K["Nc"], K["Nc_fresnel"])); for (t, x, n) in zip(K["film"], K["film_mean"], K["film_Nc"]); say(@sprintf("  film of %.1f um: mean reflectance %.3f, %.1f collisions%s", t, x, n, t > 0.336 ? "; what turns into the other field direction, which such a film also guides, is counted as lost" : "")); end
    d = load(joinpath(OUT, "cache_ports.jld2")); Q = (Y = d["Y"], x = d["x"], dt = d["dt"]); t = bl_regular(6, 0.76); ℓ = bl_mean_path(t); g = (K["mean_fresnel"] - K["mean"][1]) / ℓ; K["g"] = g; L = keysof("ports")["loss"]; K["loss"] = [L, L + g]; K["loss_cm"] = (L + g) / SIDE * 1e4; K["coll"] = [1 / L / ℓ, 1 / (L + g) / ℓ]
    E(g) = (e = [exp(-g * (i - 1) * Q.dt) for i in axes(Q.Y, 1)]; sum(e .* dropdims(sum(abs2, view(Q.Y, :, 7:16, :); dims = (2, 3)); dims = (2, 3)))); K["power"] = E(g) / E(0.0); a0 = at(Q, 0.0); a1 = at(Q, 0.0, g); K["similarity"] = abs(dot(a0, a1)) / norm(a0) / norm(a1)
    f(x) = agree(a1, at(Q, x, g))[1]; z(c) = (lo = 0.0; hi = 4L / OM; for _ in 1:14; m = (lo + hi) / 2; f(m) > c ? (lo = m) : (hi = m); end; lo); K["tol90_GHz"] = z(0.9) * NEFF / 2.083 * 299792.458 / BP.lam
    say(@sprintf("Extra loss %.3f per side. Decay %.3f instead of %.3f per side (%.0f /cm); light lasts %.1f instead of %.1f collisions; light at the readings x %.2f; 90 %% of the symbols kept within %.1f GHz; similarity of the transfer matrix at the carrier to the one with the smaller loss %.2f", g, L + g, L, K["loss_cm"], K["coll"][2], K["coll"][1], K["power"], K["tol90_GHz"], K["similarity"]))
end
devices() = section("devices") do say, K
    wall = bw_metal(NEFF, bl_metal_n(:Cu, BP.lam), OM); run(t; o...) = bp_transfer(t, OM, 9; wall, feeds = FEEDS, reads = READS, loss = keysof("pic_walls")["g"], o...); t = bl_regular(6, 0.76); a = run(t); b = run(t; shift = (0.11, 0.23)); x = agree(a, b); K["grid"] = [x[2], x[1]]; say(@sprintf("Copies of the cavity: vertices and disc radius displaced at random, 9 points per wavelength, 22 sides of time.\n  same shape, shifted grid (error of the method): similarity %.3f, equal symbols %.2f", x[2], x[1])); M = Any[]
    K["s"] = [2.0, 5.0, 10.0, 20.0]; K["sim"] = Float64[]; K["equal"] = Float64[]; for (i, s) in enumerate(K["s"]); m = run(bp_device(6, 0.76, s * 1e-3 / SIDE; rng = Xoshiro(10 + i))); x = agree(a, m); push!(K["sim"], x[2]); push!(K["equal"], x[1]); say(@sprintf("  sigma %2.0f nm: similarity %.2f, equal symbols %.2f (chance 0.0625)", s, x[2], x[1])); end
end
layer() = section("layer") do say, K
    p = keysof("ports"); need = (p["loss_late"] + keysof("pic_walls")["g"]) / SIDE * 1e4; K["need"] = need; say(@sprintf("Bonded III-V membrane, index 3.45, three wells of 8 nm, 1500 /cm in the wells for light with E normal to the layers (assumed; needs tensile wells). Lasing of the cavity near %.0f /cm", need)); K["d"] = Float64[]; K["conf"] = Float64[]; K["neff"] = Float64[]; K["gain"] = Float64[]
    for d in (0.06, 0.08, 0.10, 0.12, 0.15), g in (0.02,); q = bp_gain_layer(d, g); push!(K["d"], d); push!(K["conf"], q.conf); push!(K["neff"], q.neff); push!(K["gain"], 1500q.conf); say(@sprintf("  membrane %.0f nm, %.0f nm above the film: mode index %.3f, confinement %.2f %%, gain %.0f /cm", 1e3d, 1e3g, q.neff, 100q.conf, 1500q.conf)); end
    q = bp_gain_layer(0.10, 0.02; dx = 0.001); K["fine"] = q.conf; say(@sprintf("  check, 100 nm at half the step: %.2f %%", 100q.conf))
end
"Verilog of one reading against the integer model, and its size."
rtl() = section("rtl") do say, K
    N = 20000; g = Xoshiro(8); sg = 32.0; r2 = round(Int, 8sg^2 * log(2)); cd(mktempdir()) do
        run(`iverilog -g2005 -o tb $(joinpath(PIC, "rtl", "tb.v")) $(joinpath(PIC, "rtl", "billiard_channel.v"))`); K["mismatch"] = 0; h = bp_health(2.0); K["alarms"] = Int[]
        for (nm, mk) in (("random", k -> (clamp(floor(Int, sg * randn(g)), -128, 127), clamp(floor(Int, sg * randn(g)), -128, 127))), ("all codes", k -> (rand(g, -128:127), rand(g, -128:127))), ("stuck after 5000", k -> k < 5000 ? (rand(g, -40:40), rand(g, -40:40)) : (17, -3)), ("biased", k -> rand(g) < 0.6 ? (3, 1) : (rand(g, -40:40), rand(g, -40:40))))
            v = [mk(k) for k in 1:N]; write("in.hex", join([string(mod(i, 256) * 256 + mod(q, 256); base = 16, pad = 4) for (i, q) in v], "\n")); run(pipeline(`vvp tb +r2=$r2 +cr=$(h.repeat) +cp=$(h.proportion)`; stdout = devnull)); L = readlines("out.txt")
            s = [bp_code_symbol(i, q, r2) for (i, q) in v]; al = zeros(Bool, N); rep = 0; pr = 0; on = false; for k in 1:N; rep = k > 1 && s[k] == s[k-1] ? rep + 1 : 1; m = mod(k - 1, 512); pr = m == 0 ? 1 : pr + (s[k] == s[k-m]); on |= rep >= h.repeat || pr >= h.proportion; al[k] = on; end
            bad = count(k -> (x = split(L[k]); parse(Int, x[1]) != s[k] || (k > 1 && parse(Int, x[2]) != al[k-1])), 1:N) + (parse(Int, split(L[end])[2]) != al[end]); K["mismatch"] += bad; f = findfirst(al); push!(K["alarms"], f === nothing ? 0 : f); say("  $nm: $N samples, $bad differences from the integer model, first alarm $(f === nothing ? "none" : "at sample $f")"); end
        o = read(`yosys -p "read_verilog $(joinpath(PIC, "rtl", "billiard_channel.v")); synth -flatten -top billiard_channel; abc -g NAND; stat"`, String); t = split(split(o, "Number of cells")[end], "\n"); n(r) = sum(parse(Int, match(r"(\d+)", replace(l, r"\$_\w+_" => "")).match) for l in t if occursin(r, l); init = 0); K["ff"] = n(r"\$_S?DFF"); K["gates"] = n(r"\$_(NAND|NOT)_"); say("  synthesis with yosys to NAND2 and inverters: $(K["gates"]) gates, $(K["ff"]) flip-flops per reading"); end
end
"Numbers and tables of LaTeX/billiards_pic.tex."
function tex()
    P, H, F, O, E, B, C, D, L, V, Q = keysof.("pic_" .* ("parts", "hybrid", "fine", "tolerance", "heater", "budget", "corners", "devices", "layer", "rtl", "spec")); f(x, d = 2) = @sprintf("%.*f", d, x); sg(x, d = 2) = @sprintf("%+.*f", d, x)
    N = ["neff" => f(P["neff"], 4), "nguide" => f(P["nguide"], 3), "splitTwo" => f(P["split2"]), "splitSix" => f(P["split6"]), "splitSixSpread" => f(P["split6_spread"]), "splitTen" => f(P["split10"]), "splitTenSpread" => f(P["split10_spread"]), "coupler" => f(P["coupler"]), "couplerSpread" => f(P["coupler_spread"], 1),
         "bend" => f(P["bend"], 3), "cross" => f(P["cross"], 2), "side" => f(P["side"], 0), "portOverlap" => f(P["port_overlap"], 2), "portdB" => f(dB(P["port_overlap"]), 2), "portBack" => f(100P["port_back"], 1), "hybLoss" => f(maximum(H["loss"])), "hybLossFine" => f(maximum(F["loss"])), "hybAngle" => f(abs(H["angle"]), 1), "hybAngleFine" => f(abs(F["angle"]), 1), "hybCm" => f(100maximum(abs, H["cm"]), 0), "hybEff" => f(H["eff"]),
         "heatP" => f(E["P"], 0), "heatSix" => f(6E["P"] / 1e3, 1), "heatTau" => f(E["tau"], 0), "heatK" => f(2E["dT"], 0), "area" => f(B["area"], 1), "dieX" => f(B["die"][1], 2), "dieY" => f(B["die"][2], 2), "crossings" => B["crossings"], "pads" => B["pads"], "refdB" => f(B["ref_dB"][2], 1), "diode" => f(B["diode_uW"], 0), "current" => f(B["current_uA"], 0), "resp" => f(B["R"]),
         "ext" => f(B["ext_dB"], 0), "leak" => @sprintf("%.0f", round(B["leak"]; sigdigits = 2)), "HleakTenth" => f(B["Hleak"][3]), "photons" => @sprintf("%.0f", round(B["photons1"]; sigdigits = 2)), "clear" => f(B["clear_dB"], 1), "H" => f(B["H"]), "Hbulk" => f(B["Hbulk"]), "bulk" => f(100B["bulk"], 0), "rate" => f(B["rate"], 0), "framesSeed" => B["frames256"], "adcSix" => f(B["adc"][2]), "adcEight" => f(B["adc"][3]), "rep" => B["rep"], "prop" => B["prop"], "mWlaser" => f(B["mW"][1], 0), "mWamp" => f(B["mW"][2], 0), "mWadc" => f(B["mW"][3], 0), "mW" => f(sum(B["mW"]), 0), "pJ" => f(B["pJ"], 0),
         "tolGHz" => f(C["tol90_GHz"], 0), "tolHalf" => f(C["tol50_GHz"], 0), "tolK" => f(C["tol90_K"], 0), "filmOne" => f(C["film +1 nm"][1], 2), "filmFive" => f(C["film +5 nm"][1], 1), "filmFiveEq" => f(100C["film +5 nm"][3], 0), "sizeTen" => f(C["size +10 nm"][1], 2), "gridSim" => f(D["grid"][1], 2), "gridEq" => f(100D["grid"][2], 0),
         "layerNeed" => f(L["need"], 0), "layerThin" => f(L["gain"][3], 0), "layerThick" => f(L["gain"][5], 0), "layerIdxThin" => f(L["neff"][3]), "layerIdxThick" => f(L["neff"][5]), "gates" => V["gates"], "ff" => V["ff"], "Hcold" => f(C["T-40"][8]), "Hhot" => f(C["T125"][8]), "clearHot" => f(C["T125"][7], 1), "lockCold" => f(100C["T-40"][6], 0), "lockHot" => f(100C["T125"][6], 0)]
    p3, h3 = chip(); W = keysof("pic_walls"); po = keysof("pic3d_port"); push!(N, "tbend" => f(p3["bend"], 3), "tcross" => f(p3["cross"]), "tside" => f(keysof("pic3d_crossing")["side"], 0), "tsplitTwo" => f(p3["split2"]), "tcoupler" => f(p3["coupler"]), "tcouplerSpread" => f(p3["coupler_spread"], 1), "tsplitSix" => f(p3["split6"]), "tsplitSixSpread" => f(p3["split6_spread"]),
        "tsplitTen" => f(p3["split10"]), "tsplitTenSpread" => f(p3["split10_spread"]), "thybLoss" => f(maximum(h3["loss"])), "thybAngle" => f(abs(h3["angle"]), 1), "thybCm" => f(100maximum(abs, h3["cm"]), 0), "tportGuided" => f(100po["guided"], 0), "tportBack" => f(100po["back"], 1), "tportdB" => f(dB(p3["port_overlap"])), "tguide" => f(keysof("pic3d_check")["guide"], 3),
        "wallF" => f(W["fresnel"][1], 3), "wallN" => f(W["R"][1], 3), "wallMeanF" => f(W["mean_fresnel"], 3), "wallMean" => f(W["mean"][1], 2), "wallHalf" => f(W["mean"][2], 2), "wallTenth" => f(W["mean"][4], 2), "wallDip" => f(W["spp_deg"], 0), "wallNc" => f(W["Nc"], 0), "wallNcF" => f(W["Nc_fresnel"], 0), "wallPower" => f(W["power"], 1), "wallThick" => f(W["film_mean"][4], 2), "wallThickNc" => f(W["film_Nc"][4], 0),
        "wallCm" => f(W["loss_cm"], 0), "wallColl" => f(W["coll"][2], 0), "wallCollF" => f(W["coll"][1], 0))
    for (k, w) in (("Two", 1), ("Five", 2), ("Ten", 3), ("Twenty", 4)); push!(N, "sim$k" => f(D["sim"][w])); push!(N, "eq$k" => f(100D["equal"][w], 0)); end
    open(o -> (println(o, "% written by julia/MetaFD/scripts/98_billiard_pic.jl tex; do not edit"); for (k, v) in N; println(o, "\\newcommand{\\bp", k, "}{\\ensuremath{", v, "}}"); end), joinpath(TEX, "billiards_pic_numbers.tex"), "w")
    open(o -> for T in (-40, 0, 25, 85, 125); c = C["T$T"]; println(o, "\$$T\$ & \$", sg(c[1], 1), "\$ & ", f(c[2]), " & ", f(100c[3], 0), " & \$", sg(c[4], 2), "\$ & ", f(c[5]), " & ", f(100c[6], 0), " & ", f(c[7], 1), " & ", f(c[8]), " \\\\"); end, joinpath(TEX, "billiards_tab_corners.tex"), "w")
    open(o -> for (n, k) in (("nominal", "nominal"), ("width \$+20\$ nm", "dw+20"), ("width \$-20\$ nm", "dw-20"), ("\$-40\\degC\$", "-40 C"), ("\$125\\degC\$", "125 C"), ("\$947.0\$ nm", "+7 nm"), ("\$935.4\$ nm", "-4.6 nm")); c = O[k]; println(o, n, " & ", f(c[1]), " & ", f(c[2], 1), " & ", f(c[3]), " & ", f(c[4], 1), " & ", f(c[5]), " & \$", f(c[6], 1), "\$ & ", f(100c[8], 1), " \\\\"); end, joinpath(TEX, "billiards_tab_tol.tex"), "w"); println("wrote LaTeX/billiards_pic_numbers.tex, billiards_tab_corners.tex, billiards_tab_tol.tex")
end
const SECT = (; spec, parts, hybrid, fine, tolerance, heater, budget, corners, walls, devices, layer, rtl, tex)
for s in Symbol.(ARGS); SECT[s](); end
