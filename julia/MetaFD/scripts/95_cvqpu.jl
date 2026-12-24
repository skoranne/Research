# Squeezed-light (continuous-variable) processor on a projective plane: vacuum in the cavity, source, design (src/cvqpu.jl).
#
#   julia -O1 -t auto --project=. scripts/95_cvqpu.jl                     # example: results/cvqpu/{summary.txt, spec.json, design.json, cvqpu.png}
#   julia -O1 -t auto --project=. scripts/95_cvqpu.jl SPEC.json OUTDIR    # design only: OUTDIR/{design.json, summary.txt}
#
# CPU, about a minute (-O1 because most of it is compilation). All results are models; numbers without a measurement or simulation are marked ASSUMED in the specification.
ENV["GKSwstype"] = "100"
using MetaFD, Printf, LinearAlgebra, TOML
for f in ("vacuumqed", "spdc", "pgocs", "ocs_cad", "fdtd2d_te", "pic2d", "cvqpu"); include(joinpath(@__DIR__, "..", "src", "$f.jl")); end
using .CVQPU, .PGOCS
const VQ = VacuumQED; const HC = VQ.HBARC_J_UM4; const E0 = 8.8541878128e-12
const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const EXAMPLE = length(ARGS) < 2
const OUT = EXAMPLE ? joinpath(@__DIR__, "..", "results", "cvqpu") : ARGS[2]; mkpath(OUT)
io = IOBuffer(); say(a...) = (println(io, a...); println(a...))

function repo_spec()
    o = CVQPU.json_parse(read(joinpath(ROOT, "epic_ocs", "out", "fdtd", "optics.json"), String))
    p = match(r"designed crossing.*path loss ([\d.]+) \.\. ([\d.]+) dB", read(joinpath(ROOT, "epic_ocs", "out", "light_checks.txt"), String))
    g = TOML.parsefile(joinpath(@__DIR__, "..", "results", "shg_act", "keys_guide.toml"))
    cv_example_spec(; eta = g["eta"], cell_dB = o["cell_loss_dB"], cell_worst_dB = o["cell_worst_dB"], crossing_dB = o["crossing_dB"], path_dB = parse.(Float64, Tuple(p.captures)))
end

function vacuum_section(o)
    say("1. VACUUM IN THE CAVITY (Brown-Maclay image sum; Helfer-Lang half-space from one integral over imaginary frequency)")
    b = bm_image(1.0, 0.3); E, B, _ = VQ.correlators(VQ.Planar(VQ.PEC(), VQ.PEC(), 1.0), 0.3)
    say(@sprintf("  image sum: rho a^4 = %.9f (-pi^2/720 = %.9f); <E^2>, <B^2> at z = 0.3 a: %.6f, %.6f; Green's-function engine: %.6f, %.6f", b.rho, -π^2 / 720, b.E2, b.B2, tr(E), tr(B)))
    e1 = e2 = 0.0
    for c in (0.1, 1.0, 3.6, 13.65, 100.0, 1e4)
        h = collect(values(hl_coefficients(c))); p = collect(values(hl_closed(c))); e1 = max(e1, maximum(abs.(h ./ p .- 1)))
        E, B, _ = VQ.correlators(VQ.Planar(VQ.nondispersive(1 + c)), 1.0); g = [E[3, 3], E[1, 1] + E[2, 2], B[3, 3], B[1, 1] + B[2, 2], (tr(E) + tr(B)) / 2]; e2 = max(e2, maximum(abs.(h ./ g .- 1)))
    end
    cs = 10 .^ (0:0.001:2.5); m = argmax(c -> hl_coefficients(c).rho, cs)
    say(@sprintf("  half-space, eps = 1.1 ... 1e4: largest relative difference integral - closed forms %.1e, integral - engine %.1e", e1, e2))
    say(@sprintf("  energy density largest at chi = %.2f: %.5f hbar c/z^4 (paper: 0.0034 at 13.65)", m, hl_coefficients(m).rho))
    chi = MetaFD.sellmeier_LN(1.311)^2 - 1; h = hl_coefficients(chi); nu = 299_792_458.0 / 1.311e-6
    say("  Size for the device (LiNbO3 taken non-dispersive, chi = $(round(chi; digits = 2)); Kerr index n2 = 1.8e-19 m2/W; order of magnitude):")
    say("     z or gap um   rms vacuum E outside LiNbO3 (V/m)   Kerr index shift   resonance shift (Hz)   pressure in a LiNbO3 gap (Pa)")
    for z in (0.1, 0.5, 1.0)
        E2 = (h.Ez + h.ET) / z^4; dn = vacuum_kerr_shift(E2); LN = VQ.nondispersive(1 + chi)
        say(@sprintf("     %.1f           %.2e                           %.1e            %.1e                %.1e", z, sqrt(E2 * HC / E0), dn, nu * dn / 2.14, VQ.casimir_pressure(VQ.Planar(LN, LN, z)) * HC))
    end
    say(@sprintf("  Against a cavity linewidth of %.1e Hz the vacuum shift is negligible; it is not used in the design. What the design takes from the cavity Green's function is the pair rate below.", opo_linewidth(o)))
end

function source_section(o, d)
    say("\n2. SOURCE CHECKS")
    e = 0.0; L = 300 * 1.311 / 2 / 2.14
    for (n1, n3) in ((1.0, 1.0), (0.2, 0.5), (0.05, 0.3)), f in (0.0, 3e10, 1e11); e = max(e, abs(cavity_pairs_opo(L, 2.14, n1, n3, 1e-3, f) / cavity_pairs_green(L, 2.14, n1, n3, 1e-3, f) - 1)); end
    say(@sprintf("  low-gain pair spectrum of the cavity, input-output model against the overlap of cavity fields (spdc.jl), mirrors 13 to 91 %%, on and off resonance: largest difference %.1e", e))
    m1 = pic_slab_mode(MetaFD.sellmeier_LN(1.31), 1.0, 0.6, 1.31; pol = :E); m2 = pic_slab_mode(MetaFD.sellmeier_LN(0.655), 1.0, 0.6, 0.655; pol = :E)
    for l in eachline(joinpath(ROOT, "epic_ocs", "out", "fdtd", "shg.txt"))
        startswith(l, "true") || continue
        v = parse.(Float64, split(l, '\t')[2:end]); r = shg_film_ratio(v[1] * 1e9, m1, m2, 0.6, 1.31, 0.84, 36.09, v[5]; xs = 1.92); t = tanh(sqrt(r))^2
        say(@sprintf("  coupling against 3D FDTD (suspended poled film, epic_ocs/out/fdtd/shg.txt), pump %.1f V/nm: power ratio %.5f, from the normalised efficiency %.5f with depletion (%+.1f %%)", v[1], v[2], t, 100(t / v[2] - 1)))
    end
    sp = single_pass(o.eta, o.P, o.L; a = o.a1); say(@sprintf("  same guide and pump without mirrors: %.1f / %.1f dB squeezing / antisqueezing (closed form with distributed loss)", dB(sp[1]), -dB(sp[2])))
    s = sqrt(o.eta * o.P); s > 0 && say(@sprintf("  thickness: %.1f rad/cm of mismatch per nm (results/shg_act), so 1 rad over %.2f cm is %.3f nm; the mean can be tuned by temperature (1.08 rad/cm/K), a gradient cannot", 17.3, o.L, 1 / (17.3 * o.L)))
end

"Best nullifier squeezing against guide length with and without the output mirror, at the pump limit."
function length_scan(spec, n)
    b = CVQPU.budget(spec, n); v(k) = Float64(CVQPU.val(spec, "source", k)); Ls = [0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0]
    f(L, R) = CVQPU.optimise_source(; eta = v("eta_per_W_cm2"), a1 = CVQPU.DBCM * v("loss_signal_dB_cm"), a2 = CVQPU.DBCM * v("loss_pump_dB_cm"), R1 = v("back_mirror"), ng = v("group_index"), lam = v("wavelength_um"),
        Lmin = L, Lmax = L, Pmax = v("max_total_pump_W") / 2n, R2max = R, xmax = v("max_threshold_fraction"), etaA = b.A, etaB = b.B, sigma = Float64(CVQPU.val(spec, "detection", "phase_noise_rad")), f = v("sideband_Hz"))
    (L = Ls, cav = [f(L, 0.98) for L in Ls], one = [f(L, 0.0) for L in Ls])
end

function design_section(r, scan)
    o = r.best.src.opo; n = r.best.P.n; b = r.best.b; D = Dict(r.design); S = Dict(D["source"]); vd = Dict(D["verdict"])
    say("\n3. BEST DESIGN: plane of order $(r.best.P.q), $n points + $n lines = $(2n) modes, $(2n) squeezers, $(length(r.best.mesh.cells)) mesh cells in $n layers")
    say(@sprintf("  source: guide %.2f cm, mirrors %.3f / %.3f, pump %.1f mW each (%.0f mW in all, threshold %.1f mW each), finesse %.2f, escape %.2f", o.L, o.R1, o.R2, 1e3o.P, 2e3n * o.P, 1e3opo_threshold(o), opo_finesse(o), opo_escape(o)))
    say(@sprintf("  squeezing / antisqueezing leaving the source: %.1f / %.1f dB; pump within 0.1 dB of the best result: %.0f mW in all; best without output mirror: %.2f dB against %.2f dB", S["squeezing_dB"], S["antisqueezing_dB"], 1e3r.pmin, r.best.dB_no_mirror, r.best.dB))
    say(@sprintf("  loss: coupling %.2f, 50:50 cell %.2f, crossings %.2f, mesh %.2f (lines only), detector %.2f dB; points %.2f dB, lines %.2f dB", dB.((b.coupling, b.splitter, b.crossings, b.mesh, b.detector, b.A * r.best.src.pad, b.B))...))
    say(@sprintf("  classical light through the switch: %.1f mW at 1311 nm per doubler, %.0f mW per oscillator, laser %.2f W before the worst path (light at 655 nm cannot pass a silicon switch, so the pump is doubled behind it)", 1e3r.drive, 1e3Dict(D["classical_light"])["local_oscillator_W_per_detector"], r.laser))
    if scan !== nothing
        say("  guide length (cm), best nullifier with / without output mirror (dB), output mirror:")
        for (L, c, s) in zip(scan.L, scan.cav, scan.one); say(@sprintf("     %.2f   %.2f   %.2f   %.2f", L, dB(c.s), dB(s.s), c.opo.R2)); end
    end
    say("\n4. ALL ORDERS (nullifier = worst of 2n; 'errors' = worst of 8 draws of cell-angle errors)")
    say("  q  modes  nullifier dB  with errors  margin dB (> 0: fully inseparable)  ebits any pair (worst)  common line in p only  direct pair of the same source")
    for x in r.runs; say(@sprintf("  %d  %3d    %5.2f         %5.2f        %+5.2f                                %.3f                   %.3f                  %.2f", x.P.q, 2x.P.n, x.dB, x.dB_err, x.margin, x.en, x.en_plain, x.en_direct)); end
    say("\n5. TWO USES OF THE SWITCH (nullifier dB / margin dB)")
    for x in r.runs
        say(@sprintf("  q = %d: (b) classical light only %.2f / %+.2f;  (a) squeezed light through it, lines half only: ", x.P.q, x.dB, vlf_margin(nullifiers(x.V, x.M), x.M, x.P)) * join((@sprintf("%.1f dB path %.2f / %+.2f (loss alone caps squeezing at %.2f dB)", t.loss, t.dB, t.margin, t.cap) for t in x.through), "; "))
    end
    say("\n6. WHAT LIMITS THE BEST DESIGN (nullifier dB after re-optimising the source)")
    for (c, v) in r.limits; say(@sprintf("  %-56s %5.2f", c, v)); end
    yes(x) = x ? "yes" : "NO"
    say("\n7. VERDICT")
    say(@sprintf("  nullifier squeezing %.2f dB, target %.1f dB: %s", vd["nullifier_dB"], vd["target_nullifier_dB"], yes(vd["meets_nullifier"])))
    say(@sprintf("  entanglement margin %+.2f dB (van Loock-Furusawa): fully inseparable: %s", vd["entanglement_margin_dB"], yes(vd["fully_inseparable"])))
    say("  fault tolerant: NO. Reference values: below 10 dB with analog GKP error correction (arXiv:1712.00294), 12.7 dB for a complete architecture (arXiv:2101.03014).")
    say("  Gaussian states with homodyne detection are classically simulable; no non-Gaussian resource (GKP, photon counting) is designed. No quantum advantage is claimed.")
    say("  Not modelled: chip layout, pump rejection, two-photon absorption of the pump laser in the switch, photorefraction, crosstalk between modes, sidewall and thickness variation, feed-forward electronics.")
end

function figure(r, scan)
    P = Main.Plots; ink = "#191919"; mut = "#666666"; c1, c2, c3 = "#257de0", "#f47230", "#00b894"; o = r.best.src.opo
    base = (framestyle = :axes, grid = :y, gridalpha = 0.12, foreground_color_axis = mut, foreground_color_text = mut, foreground_color_guide = ink, titlefontsize = 10, titlelocation = :left, guidefontsize = 9, tickfontsize = 8, legendfontsize = 8, foreground_color_legend = nothing, background_color_legend = nothing)
    a = P.plot(scan.L, [dB(x.s) for x in scan.cav]; lw = 2, c = c1, marker = :circle, ms = 4, msw = 0, label = "with output mirror", xlabel = "guide length (cm)", ylabel = "nullifier squeezing (dB)", title = "The cavity helps most in short guides", ylims = (0, 6), legend = :bottomright, base...)
    P.plot!(a, scan.L, [dB(x.s) for x in scan.one]; lw = 2, c = c2, marker = :circle, ms = 4, msw = 0, label = "single pass")
    f = 10 .^ range(7, 9.8; length = 200); v = [opo_quadratures(o; f = x) for x in f]
    b = P.plot(f ./ 1e9, [dB(x[1]) for x in v]; lw = 2, c = c1, xscale = :log10, label = "squeezed quadrature", xlabel = "sideband frequency (GHz)", ylabel = "below vacuum (dB)", title = "Light leaving one source", legend = :topright, ylims = (-17, 20), xticks = ([0.01, 0.1, 1], ["0.01", "0.1", "1"]), base...)
    P.plot!(b, f ./ 1e9, [dB(x[2]) for x in v]; lw = 2, c = c2, label = "antisqueezed quadrature"); P.hline!(b, [0]; c = mut, lw = 1, label = "")
    nr = length(r.runs); xs = 1:nr
    c = P.plot(; xticks = (xs, ["q = $(x.P.q)\n$(2x.P.n) modes" for x in r.runs]), ylabel = "worst nullifier (dB)", title = "Keep squeezed light out of the switch", ylims = (0, 7), xlims = (0.4, nr + 0.6), legend = :topright, base...)
    for (k, (lab, col, g)) in enumerate((("switch carries classical light", c1, x -> x.dB), ("squeezed light, best path", c2, x -> x.through[1].dB), ("squeezed light, worst path", c3, x -> x.through[end].dB)))
        y = g.(r.runs); X = xs .+ (k - 2) * 0.26; P.bar!(c, X, y; bar_width = 0.23, c = col, lw = 0, label = lab)
        for (u, w) in zip(X, y); P.annotate!(c, u, w + 0.22, P.text(@sprintf("%.1f", w), 7, ink)); end
    end
    for (x, q) in zip(xs, r.runs); t = -10log10(maximum(q.M)); P.plot!(c, [x - 0.42, x + 0.42], [t, t]; c = ink, lw = 1.5, ls = :dash, label = x == 1 ? "needed for full inseparability" : ""); end
    L = reverse(r.limits); y = last.(L); lab = replace.(first.(L), "detector 99 %, coupling 0.05 dB, cell 0.01 dB, 5 mrad" => "detector 99 %, coupling 0.05 dB,\ncells 0.01 dB, 5 mrad", "cells at their worst wavelength" => "cells, worst wavelength")
    d = P.bar(1:length(L), y; orientation = :h, bar_width = 0.6, c = c1, lw = 0, label = "", yticks = (1:length(L), lab), xlabel = "nullifier squeezing (dB), q = $(r.best.P.q)", title = "Detector and coupling limit the design", xlims = (0, 13), ylims = (0.4, length(L) + 1.6), base..., grid = :x)
    for (k, w) in enumerate(y); P.annotate!(d, w + 0.2, k, P.text(@sprintf("%.1f", w), 7, ink, :left)); end
    P.vline!(d, [10]; c = ink, lw = 1.5, ls = :dash, label = ""); P.annotate!(d, 10.15, length(L) + 1.2, P.text("10 dB", 7, ink, :left))
    P.savefig(P.plot(a, b, c, d; layout = (2, 2), size = (1250, 850), dpi = 130, left_margin = 6P.mm, bottom_margin = 5P.mm, top_margin = 3P.mm), joinpath(OUT, "cvqpu.png"))
end

t0 = time()
text = isempty(ARGS) ? CVQPU.json_string(repo_spec()) : read(ARGS[1], String)
spec = CVQPU.json_parse(text); r = cv_design(spec); o = r.best.src.opo
say("Continuous-variable processor on a projective plane (scripts/95_cvqpu.jl, src/cvqpu.jl). Models only, no hardware.\nSqueezing in dB below the vacuum, positive is better.\n")
EXAMPLE && vacuum_section(o)
EXAMPLE && source_section(o, r.design)
scan = EXAMPLE ? length_scan(spec, r.best.P.n) : nothing
design_section(r, scan)
say("\nAssumed numbers of the specification:")
for a in ("source", "optics", "detection"), (k, v) in sort!(collect(spec[a]); by = first); startswith(v["source"], "ASSUMED") && say("  $a.$k = $(v["value"])   ($(v["source"]))"); end
isempty(ARGS) && write(joinpath(OUT, "spec.json"), text)
write(joinpath(OUT, "design.json"), CVQPU.json_string(r.design)); write(joinpath(OUT, "summary.txt"), take!(io))
if EXAMPLE; @eval using Plots; Base.invokelatest(figure, r, scan); end
@printf("[%.0f s] written to %s\n", time() - t0, relpath(OUT))
