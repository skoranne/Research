# Second-harmonic generation as an activation function: which functions a poled lithium niobate guide can compute, how accurately, and whether
# it beats the electronic circuit it would replace (src/shg_act.jl).
#
#   julia -t auto --project=. scripts/92_shg_activation.jl [transfer|guide|tolerance|fdtd|energy|summary|all]
#
# Each section writes results/shg_act/<section>.txt and keys_<section>.toml. All of it runs on a CPU in about two minutes.
ENV["GKSwstype"] = "100"
using MetaFD, Printf, SparseArrays, LinearAlgebra, TOML
for f in ("fdtd2d_te.jl", "pic2d.jl", "pic_trans.jl", "shg_act.jl"); include(joinpath(@__DIR__, "..", "src", f)); end
const OUT = joinpath(@__DIR__, "..", "results", "shg_act"); mkpath(OUT)

# Assumptions that no model here supplies
const A = (loss1_dB_cm = 0.1, loss2_dB_cm = 0.3,          # guide loss at 1311 and 655 nm
    baud = 25e9, wallplug = 0.15,                          # symbol rate; laser and coupling, electrical to light in the guide
    mul8_pJ = 0.2, add8_pJ = 0.03,                         # 8-bit integer multiply and add at 45 nm, Horowitz, ISSCC 2014
    mul8_130_pJ = 2.3)                                     # 8 x 8 bit multiplier at 130 nm, scaled estimate of LaTeX/pgocs_epic.tex
const LSB4 = 1 / 32                                        # one step of an 8-bit number that covers -4 ... 4
const GEOM = (w = 0.8, t = 0.6)

function section(f, name)
    io = IOBuffer(); K = Dict{String, Any}(); t = @elapsed f((a...) -> println(io, a...), K)
    s = "# $name   CPU $(Threads.nthreads()) threads\n" * String(take!(io))
    write(joinpath(OUT, "$name.txt"), s); open(o -> TOML.print(o, K; sorted = true), joinpath(OUT, "keys_$name.toml"), "w")
    println(s, @sprintf("[%s done in %.1f s]\n", name, t))
end
keysof(n) = TOML.parsefile(joinpath(OUT, "keys_$n.toml"))
pmap_(f, xs) = (r = Vector{Any}(undef, length(xs)); Threads.@threads :greedy for i in eachindex(xs); r[i] = f(xs[i]); end; r)

transfer() = section("transfer") do say, K
    e = maximum(abs(y / 2 + shga_out(y / 2) - silu(y)) for y in -12:0.01:12); K["silu_identity_err"] = e
    say("What a lossless, phase-matched guide computes (closed form). Unit of power P0 = 1/(eta L^2).")
    say(@sprintf("SiLU(y) = y/2 + (y/2) tanh(y/2): input at 1311 nm plus its second harmonic. Largest difference over |y| <= 12: %.1e (rounding).", e))
    say("\nReLU, signal at 655 nm, constant bias at 1311 nm; best bias and gain for a signal range -X ... X (fields in sqrt(P0)):")
    say("    X    bias   gain   largest error / X")
    for X in (0.5, 1.0, 1.5, 1.75, 2.0, 2.25, 2.5, 3.0, 4.0)
        r = shga_relu_fit(X); say(@sprintf("  %.2f   %.2f   %.2f   %5.1f %%", X, r.bias, r.gain, 100r.err))
        haskey(K, "relu_err") && K["relu_err"] <= r.err || (K["relu_err"] = r.err; K["relu_X"] = X; K["relu_bias"] = r.bias; K["relu_gain"] = r.gain)
    end
    say(@sprintf("  A rounded ReLU at best: %.0f %% of full scale. An 8-bit number needs 0.4 %%.", 100K["relu_err"]))
end

guide() = section("guide") do say, K
    say("Fully etched LiNbO3 strip in oxide, X-cut, TE00 at 1311 -> TE00 at 655.5 nm, first-order poling, d33 = $(SHGA_D33) pm/V.")
    say("Semi-vectorial modes; the strip geometry is an assumption (no public process data).")
    say("  w um  t um   n(1311)  n(655)  area um2   eta 1/(W cm2)  period um   d(mismatch)/dw    /dt   (rad per cm per nm)   /dT (rad per cm per K)   walk-off ps/cm")
    gs = [(w, t) for t in (0.4, 0.5, 0.6, 0.7) for w in (0.6, 0.8, 1.2, 1.8)]
    for ((w, t), (g, s)) in zip(gs, pmap_(p -> (shga_guide(p...; h = 0.05, half = 1.6), shga_sensitivity(p...; h = 0.05, half = 1.6)), gs))
        say(@sprintf("  %.1f   %.1f   %.4f   %.4f   %.3f      %6.1f        %.3f       %+8.2f  %+8.2f                       %+.2f               %+.2f",
            w, t, g.n1, g.n2, g.area, g.eta, g.period, 1e4s.dw, 1e4s.dt, 1e4s.dT, s.walkoff_ps_cm))
    end
    g = shga_guide(GEOM...); s = shga_sensitivity(GEOM...)
    say(@sprintf("chosen: %.1f x %.1f um on a 25 nm grid: eta %.1f /(W cm2), period %.3f um; mismatch %+.2f rad/cm per nm of width, %+.2f per nm of thickness,",
        GEOM..., g.eta, g.period, 1e4s.dw, 1e4s.dt))
    say(@sprintf("  %+.2f per nm of wavelength, %+.2f per kelvin; the two waves separate by %.2f ps per cm. d33 = 19.5 pm/V instead: eta %.1f.",
        1e4s.dlam, 1e4s.dT, s.walkoff_ps_cm, shga_guide(GEOM...; d33 = 19.5).eta))
    c = shga_guide(GEOM...; h = 0.05, half = 1.6); sc = shga_sensitivity(GEOM...; h = 0.05, half = 1.6)
    say(@sprintf("  50 nm grid instead of 25 nm: indices %+.4f and %+.4f, eta %+.1f %%, thickness sensitivity %+.0f %%.", c.n1 - g.n1, c.n2 - g.n2, 100(c.eta / g.eta - 1), 100(sc.dt / s.dt - 1)))
    say("  Not modelled: mixing with quasi-TM modes, sloped walls, photorefractive drift, light scattered or absorbed at 655 nm beyond the assumed loss.")
    merge!(K, Dict("eta" => g.eta, "period_um" => g.period, "area_um2" => g.area, "dw" => 1e4s.dw, "dt" => 1e4s.dt, "dlam" => 1e4s.dlam, "dT" => 1e4s.dT, "walkoff_ps_cm" => s.walkoff_ps_cm))
end

tolerance() = section("tolerance") do say, K
    G = keysof("guide"); a1 = A.loss1_dB_cm * log(10) / 10; a2 = A.loss2_dB_cm * log(10) / 10
    say("SiLU by a real guide. Error allowed: one step of an 8-bit number on -4 ... 4 ($(LSB4)); one read-out gain and one oscillator phase are set, nothing else.")
    say("  range |y| <=   mismatch allowed (rad)   end-to-end change of the mismatch allowed, mean tuned away (rad)")
    lim = pmap_(((y, o),) -> shga_delta_max(LSB4 * y / 4; ymax = y, of = o), [(y, o) for y in (2.0, 4.0, 8.0) for o in (:delta, :bow)])
    for (i, y) in enumerate((2.0, 4.0, 8.0)); say(@sprintf("     %.0f                 %.3f                    %s%.2f", y, lim[2i-1], lim[2i] > 23.9 ? ">" : " ", lim[2i])); end
    d4, b4 = lim[3], lim[4]; K["delta4"] = d4; K["bow4"] = b4; K["delta8"] = lim[5]; K["bow8"] = lim[6]
    say("  (the error may grow with the range: always 1/128 of it)")
    say("\n  L cm   P0 mW   loss error, 8-bit steps   uniform thickness error nm   temperature +- K   wavelength +- nm   thickness change along the guide nm")
    for L in (0.1, 0.2, 0.5, 1.0, 2.0)
        e, = shga_silu_error(4.0; l1 = a1 * L, l2 = a2 * L)
        say(@sprintf("  %.1f   %7.1f          %.2f                     %.3f                     %.2f              %.3f                 %.2f", L, 1e3 / (G["eta"] * L^2), e / LSB4,
            d4 / abs(G["dt"] * L), d4 / abs(G["dT"] * L), d4 / abs(G["dlam"] * L), b4 / abs(G["dt"] * L)))
        L == 1.0 && merge!(K, Dict("P0_mW" => 1e3 / (G["eta"]), "thick_nm" => d4 / abs(G["dt"]), "temp_K" => d4 / abs(G["dT"]), "lam_nm" => d4 / abs(G["dlam"]), "bow_nm" => b4 / abs(G["dt"]), "loss_lsb" => e / LSB4))
    end
    say(@sprintf("  A uniform error can be tuned away by temperature: 1 nm of thickness needs %.0f K. A change along the guide cannot.", abs(G["dt"] / G["dT"])))
    say("  The four CWDM4 wavelengths, 20 nm apart, need four guides with their own poling.")
    K["K_per_nm"] = abs(G["dt"] / G["dT"])
end

fdtd() = section("fdtd") do say, K
    say("chi2 FDTD (1D, compact 4th order, LiNbO3 with its dispersion, 8 poling periods = 0.1 mm, fields up to 0.6 V/nm so that a short crystal does the")
    say("work of a long one) against the closed form. The poling period follows the indices of the grid. No fitted number.")
    As = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.55]; r0 = shga_fdtd(1e-3; ppw = 12); per_u = r0.u / 1e-3
    b, X = keysof("transfer")["relu_bias"], 1.5; xs = [-1.5, -1.0, -0.5, 0.5, 1.0, 1.5]
    jobs = Any[(a, 0.0, 0.0) for a in As]; append!(jobs, [(0.02, 0.0, 0.0), (0.0, 0.02, 0.0)])
    R = pmap_(j -> shga_fdtd(j...; ppw = 12), jobs)
    say("\n SiLU, unbiased:  field V/nm     y      harmonic v (FDTD)   u tanh u    pump left (FDTD)   sech u    SiLU(y) (FDTD)   exact    error"); worst = 0.0
    for (a, r) in zip(As, R)
        v = abs(r.a2) * r.scale; y = 2r.u; e = r.u + v - silu(y); worst = max(worst, abs(e))
        say(@sprintf("                    %.2f       %.3f       %.4f            %.4f          %.4f          %.4f        %.4f         %.4f   %+.4f", a, y, v, shga_out(r.u), abs(r.a1) / a, sech(r.u), r.u + v, silu(y), e))
    end
    K["silu_fdtd_err"] = worst; K["silu_fdtd_ymax"] = 2R[length(As)].u; K["smallest_ratio"] = abs(R[1].a2) * R[1].scale / shga_out(R[1].u)
    ph = angle(R[end].a2) - angle(R[end-1].a2)                           # turns the launched harmonic into the phase of the generated one
    Q = pmap_(x -> shga_fdtd(b / per_u, abs(x) / r0.scale, ph + (x < 0 ? π : 0.0); ppw = 12), xs); ref = cis(-angle(R[end-1].a2)); wr = 0.0
    say(@sprintf("\n ReLU, bias %.2f:   x      v (FDTD)   closed form", b))
    for (x, q) in zip(xs, Q)
        v = real(q.a2 * ref) * q.scale; wr = max(wr, abs(v - shga_out(b, x))); say(@sprintf("                  %+.1f     %+.4f    %+.4f", x, v, shga_out(b, x)))
    end
    K["relu_fdtd_err"] = wr; fails = sum(r.fails for r in [R; Q]); K["newton_fails"] = fails
    say(@sprintf("\n largest difference: SiLU %.4f for y up to %.1f, ReLU arrangement %.4f; failed constitutive solves: %d", worst, K["silu_fdtd_ymax"], wr, fails))
    u = R[length(As)].u; d8 = abs(shga_domains(u, 8)[2]) - shga_out(u); dcm = abs(shga_domains(u, 3496)[2]) - shga_out(u); K["domain_gap_8"] = d8
    say(" The deficit at high field is the action of the harmonic on the pump inside each domain, which the average 2/pi leaves out. Coupled modes with every")
    say(@sprintf(" domain resolved give %+.4f for the last SiLU row (FDTD %+.4f), falling as 1/periods^2: %+.0e in a 1 cm guide of 3496 periods.", d8, abs(R[length(As)].a2) * R[length(As)].scale - shga_out(u), dcm))
end

energy() = section("energy") do say, K
    P0 = keysof("tolerance")["P0_mW"] * 1e-3; w = keysof("guide")["walkoff_ps_cm"] * 1e-12; tau = 1 / A.baud; hv = SHGA_HC / 0.6555e-6
    N0 = P0 * tau / hv
    say(@sprintf("1 cm guide: P0 = %.1f mW; one symbol of %.0f ps at P0 = %.2f pJ = %.1e photons at 655 nm. Wall plug to guide %.0f %% (assumed).", 1e3P0, 1e12tau, 1e12P0 * tau, N0, 100A.wallplug))
    say("\nSiLU, energy per activation (light in the guide / from the wall), y with rms value:")
    for (nm, t) in (("symbol $(round(Int, 1e12tau)) ps", tau), (@sprintf("flat pulse of 4 walk-offs, %.0f ps", 4e12w), 4w)), yr in (1.0, 2.0)
        E = shga_energy(P0, t; yrms = yr); say(@sprintf("  %-34s  y rms %.0f:  %.3f / %.2f pJ", nm, yr, 1e12E, 1e12E / A.wallplug))
        yr == 1.0 && (K[t == tau ? "silu_pJ" : "silu_pulse_pJ"] = 1e12E / A.wallplug)
    end
    lut = A.mul8_pJ + A.add8_pJ; K["silu_elec_pJ"] = lut; K["silu_elec130_pJ"] = A.mul8_130_pJ * lut / A.mul8_pJ
    say(@sprintf("  electronic: piecewise linear, one 8-bit multiply and one add: %.2f pJ at 45 nm (Horowitz), about %.1f pJ at 130 nm (scaled).", lut, K["silu_elec130_pJ"]))
    say(@sprintf("  shot noise of the reading: %.1e of an 8-bit step on -4 ... 4: not a limit.", 0.5 / sqrt(N0) / LSB4))
    say("\nReLU^2 of the ternary engine: harmonic of a weak signal. Full scale u_max; distortion and shot noise as parts of full scale:")
    for u in (0.05, 0.1, 0.2, 0.4)
        d, n = shga_square(u, N0); say(@sprintf("  u_max %.2f: peak light %.4f pJ, distortion %.4f %%, noise %.4f %%", u, 1e12u^2 * P0 * tau, 100d, 100n))
        u == 0.2 && (K["sq_dist"] = d; K["sq_noise"] = n; K["sq_pJ"] = 1e12u^2 * P0 * tau)
    end
    say("  It works, but a photodiode already returns the square of the field, without a crystal, a pump level or a 655 nm oscillator.")
    say("\nWhere the light for y comes from (N = 64 inputs, M = 64 outputs, ternary weights with mean square 2/3, inputs with mean square 1/3, y rms 1):")
    Py = P0 / 4; per = 64 * Py / (2 / 3 * 1 / 3); K["crossbar_pJ_mac"] = 1e12per * tau / A.wallplug / 64
    say(@sprintf("  field-summing crossbar (1/M split, 1/N combiner): %.2f W of laser light per output, %.2f pJ per product from the wall;", per, K["crossbar_pJ_mac"]))
    say(@sprintf("  an 8-bit electronic multiply is %.2f pJ at 45 nm and a ternary one much less. A lossless interferometer mesh avoids the splitting: %.1f mW per output.", A.mul8_pJ, 1e3Py))
    say("  If y is a number in a register, its converter to light can carry the table of SiLU at no cost, and the guide has nothing left to do.")
say("  Not counted for the guide: the 655 nm oscillator, its phase lock, the detector, the temperature control.")
say("  A detector that sums photocurrents (the optical multiplier of LaTeX/pgocs_epic.tex) leaves no light to activate: y is already a voltage.")
    K["gap_pJ"] = K["silu_pJ"] - lut
end

summary() = begin
    T, G, L, F, E = keysof.(("transfer", "guide", "tolerance", "fdtd", "energy"))
    s = """
# SHG as an activation function: summary (scripts/92_shg_activation.jl)
function                          SHG result                                                              replaces                          verdict
SiLU (Llama, Qwen class)          exact identity; chi2 FDTD within $(@sprintf("%.3f", F["silu_fdtd_err"])) for y up to $(@sprintf("%.1f", F["silu_fdtd_ymax"]))                    multiply + add                    the one real match
ReLU^2 (ternary engine)           square; distortion $(@sprintf("%.1f", 100E["sq_dist"])) %, shot noise $(@sprintf("%.1f", 100E["sq_noise"])) % of full scale               two multiplies in relu(g)^2 u     a photodiode squares for free
ReLU (GDN engine, ternary sign)   $(@sprintf("%.0f", 100T["relu_err"])) % of full scale at best                                               a multiplexer                     no
sigmoid gate (GDN engine)         no direct form found (tanh appears only as a ratio of two fields)       piecewise-linear table            no

SiLU guide, 1 cm, $(GEOM.w) x $(GEOM.t) um strip: P0 = $(@sprintf("%.1f", L["P0_mW"])) mW, poling period $(@sprintf("%.2f", G["period_um"])) um.
Energy per activation from the wall (y rms 1): $(@sprintf("%.2f", E["silu_pJ"])) pJ at 25 Gbaud, $(@sprintf("%.2f", E["silu_pulse_pJ"])) pJ with $(@sprintf("%.0f", 4G["walkoff_ps_cm"])) ps pulses;
  electronic $(@sprintf("%.2f", E["silu_elec_pJ"])) pJ at 45 nm, about $(@sprintf("%.1f", E["silu_elec130_pJ"])) pJ at 130 nm.
Tolerances for 8 bits on -4 ... 4: +-$(@sprintf("%.2f", L["temp_K"])) K, +-$(@sprintf("%.2f", L["lam_nm"])) nm of wavelength, $(@sprintf("%.2f", L["bow_nm"])) nm change of film thickness along the 1 cm.

Verdict: SHG computes one activation of interest, SiLU, and computes it exactly. It pays only where y already exists as light of about $(@sprintf("%.0f", L["P0_mW"] / 4)) mW per
output, that is after a low-loss interferometer mesh, and with pulses. After a detector (every optical multiplier designed here so far) or a memory
the electronic circuit is better: the converter to light could carry the function itself. For the two engines of bsc_julia (ReLU^2, ReLU, a
piecewise-linear gate) SHG brings nothing.
"""
    write(joinpath(OUT, "summary.txt"), s); println(s)
end

const SECTIONS = (; transfer, guide, tolerance, fdtd, energy, summary)
what = isempty(ARGS) ? "all" : ARGS[1]
what == "all" ? foreach(f -> f(), SECTIONS) : what == "none" ? nothing : SECTIONS[Symbol(what)]()
