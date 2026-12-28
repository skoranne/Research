# SkyWater SP90-class heterogeneous SiN + TFLN platform: what the compact-4 solvers say it can do, and where the limits are.
#   julia -t 16 --project=. scripts/88_skywater_tfln.jl SECTION
# SECTION (each writes results/skywater_tfln/<section>.txt, keys_<section>.toml and PNGs):
#   modes       TFLN rib TE00 at 1550 / 775 nm: semi-vectorial FD mode solver, grid convergence, slab / transfer-matrix checks
#   eo          electro-optic overlap Γ and Vπ·L vs electrode gap (Laplace + mode solver; Γ formula vs perturbed re-solve),
#               optical loss from the Au electrodes
#   rf          travelling-wave bandwidth: optical group index vs quasi-static RF index of the GSG line (capacitance), Z0
#   mzi         switch: extinction / crosstalk vs splitter and loss imbalance, arm-width phase error, and the Pockels phase
#               in 1D time-domain compact-4 vs Yee propagation against the analytic phase
#   transition  SiN -> TFLN dual taper: 2D compact-4 FDTD vs Yee vs forward EME vs Landau-Zener; gap / thickness tolerance;
#   lateral     lateral misalignment of the taper from 3D cross-section supermodes + Landau-Zener
#   fiber       SP-PKG-type fiber edge coupling to a SiN inverse taper: mode overlap vs tip width, offsets, gap, wavelength;
#               2D compact-4 FDTD check of the overlap + facet model
#   nonlinear   χ2 SHG and cascaded phase in the un-poled TFLN arm, Kerr in LN / SiN (and Si with TPA + FCA for reference);
#               1D compact-4 χ2/χ3 FDTD vs coupled-mode theory; power thresholds
#   thermal     thermo-optic sensitivity (mode-solver dn_eff/dT), pyroelectric and DC-drift notes (literature)
#   iiiv        III-V (InGaAs) evanescent photodiode on SiN: modal absorption and responsivity from the mode solver
#   summary     results/skywater_tfln/summary.txt from the keys_*.toml files
#   all         every section in order
# Assumptions (not SkyWater specs; SkyWater publishes no SP90 device numbers, see summary.txt "Sources"): X-cut LN 600 nm,
# 300 nm rib etch, 1.2 um rib, Au 0.8 um electrodes on the slab, 4.7 um SiO2 on Si, air top; SiN 400 nm (Luke 2015 index)
# in SiO2; r33 30.9 pm/V, d33 25.2 pm/V; SMF-28-like fiber (8.2 um core, index-step NA 0.12: MFD 10.4 um at 1550 nm).
ENV["GKSwstype"] = "100"
using LinearAlgebra, Printf, Statistics, TOML
using MetaFD
using Plots
include(joinpath(@__DIR__, "..", "src", "hetero_pic.jl")); using .HeteroPIC
using .HeteroPIC: n_ln, n_sio2, Rect, C0, EPS0
const HP = HeteroPIC
const OUT = joinpath(@__DIR__, "..", "results", "skywater_tfln"); mkpath(OUT)
const SECTION = isempty(ARGS) ? "modes" : ARGS[1]
BLAS.set_num_threads(4)

function logger(name)
    io = open(joinpath(OUT, name * ".txt"), "w")
    say(a...) = (s = string(a...); println(s); println(io, s); flush(io))
    io, say
end
function keys!(name, d::Dict)
    open(io -> TOML.print(io, Dict(String(k) => (v isa Integer ? v : v isa Real ? Float64(v) : string(v)) for (k, v) in d); sorted = true),
         joinpath(OUT, "keys_" * name * ".toml"), "w")
end
readkeys(name) = (p = joinpath(OUT, "keys_" * name * ".toml"); isfile(p) ? TOML.parsefile(p) : Dict{String, Any}())
dBcm(nim, λ) = 20 / log(10) * (2π / λ) * nim * 1e4      # Im n_eff -> dB/cm (power)
slope(x, y) = sum((x .- mean(x)) .* (y .- mean(y))) / sum((x .- mean(x)) .^ 2)

# ---------------------------------------------------------------- the TFLN arm cross-section
const LN_T = 0.6; const LN_SLAB = 0.3; const RIB_W = 1.2; const AU_T = 0.8
"Rectangles of the TFLN arm: SiO2 below y = 0, LN slab [0, 0.3], rib [0.3, 0.6] of width w, Au on the slab at gap g (g = Inf: none)."
function arm_rects(; g = Inf, w = RIB_W, t = LN_T, slab = LN_SLAB, wel = 8.0, dx = 0.0, box = 4.7, si = false)
    r = [Rect(-1e3, 1e3, -1e3, 0.0, :sio2), Rect(-1e3, 1e3, 0.0, t - (LN_T - slab), :ln), Rect(-w / 2, w / 2, 0.0, t, :ln)]
    si && pushfirst!(r, Rect(-1e3, 1e3, -1e3, -box, :si))
    if isfinite(g)
        push!(r, Rect(-g / 2 - wel + dx, -g / 2 + dx, slab, slab + AU_T, :au, 1), Rect(g / 2 + dx, g / 2 + wel + dx, slab, slab + AU_T, :au, 2))
    end
    r
end
epsopt(λ) = m -> m === :ln ? n_ln(λ, :e)^2 : m === :sio2 ? n_sio2(λ)^2 : m === :sin ? n_sin(λ)^2 : m === :si ? n_si(λ)^2 :
                 m === :au ? eps_au(λ) : m === :ingaas ? n_ingaas(λ)^2 : 1.0 + 0im
"TE00 of the TFLN arm (no electrodes): (neff, E, xs, ys, eps)."
function arm_mode(λ; h = 0.025, w = RIB_W, t = LN_T, halfw = 3.0, nmodes = 1, dn_ln = 0.0, dn_ox = 0.0)
    xs = collect(-halfw:h:halfw); ys = collect(-1.6:h:1.8)
    ep = m -> m === :ln ? (n_ln(λ, :e) + dn_ln)^2 : m === :sio2 ? (n_sio2(λ) + dn_ox)^2 : real(epsopt(λ)(m))
    E = paint_eps(xs, ys, arm_rects(; w, t), :air, ep)
    n, F = te_modes(E, h, h, λ; nmodes)
    n, F, xs, ys, E
end

# ================================================================ modes
function sec_modes()
    io, say = logger("modes")
    say("# TFLN rib TE00 (X-cut, E along c = n_e): LN $(LN_T) um, etch $(LN_T - LN_SLAB) um, rib $(RIB_W) um, SiO2 below, air above")
    say("## (1) solver checks")
    λ = 1.55; nc = n_ln(λ); ns = n_sio2(λ)
    an = slab_neff(nc, ns, 1.0, LN_T, λ)
    for h in (0.02, 0.01, 0.005)
        ys = collect(-2:h:3); e = [y < 0 ? ns^2 : y < LN_T ? nc^2 : 1.0 for y in ys]
        n, _ = slab_modes(e, h, λ)
        say(@sprintf("   TE slab LN %.1f um / SiO2 / air: analytic %.8f, FD h = %.3f: %.8f (err %.2e)", LN_T, an, h, real(n[1]), real(n[1]) - an))
    end
    ea = eps_au(λ)
    for d in (0.3, 0.6)
        ref = multilayer_neff(ComplexF64[ns^2, nc^2, ns^2, ea, ns^2], [0, LN_T, d, 0.3, 0], λ, 1.89; pol = :TM)
        for h in (0.01, 0.0025)
            xs = collect(-2:h:(LN_T + d + 1.8))
            e = reshape(ComplexF64[x < 0 ? ns^2 : x < LN_T ? nc^2 : x < LN_T + d ? ns^2 : x < LN_T + d + 0.3 ? ea : ns^2 for x in xs], :, 1)
            n, _ = te_modes(e, h, 1.0, λ; nshift = real(ref))
            nn = sqrt(n[1]^2 + 2 / (2π / λ)^2)
            say(@sprintf("   x-operator (E normal to Au, d = %.1f um): transfer matrix %.6f + %.3e i (%.3f dB/cm); FD h = %.4f: %.6f + %.3e i (%.3f dB/cm)",
                         d, real(ref), imag(ref), dBcm(imag(ref), λ), h, real(nn), imag(nn), dBcm(imag(nn), λ)))
        end
    end
    say("## (2) rib TE00 vs grid h (cell-averaged ε). Interfaces fall at different sub-cell positions for each h and the rib corners")
    say("   are field singularities of the semi-vectorial operator, so convergence is not monotone below ~1e-4: quote n(h = 0.01) ± spread.")
    K = Dict{Symbol, Any}()
    for λ in (1.55, 0.775)
        hs = (0.04, 0.03, 0.02, 0.015, 0.01); ns_ = [real(arm_mode(λ; h, halfw = 2.5)[1][1]) for h in hs]
        spread = maximum(abs.(ns_[3:end] .- ns_[end]))
        say(@sprintf("   λ = %.3f: neff(h = %s) = %s -> %.5f ± %.1e", λ, join(hs, "/"), join([@sprintf("%.6f", x) for x in ns_], " / "), ns_[end], spread))
        K[Symbol("neff_", round(Int, 1000λ))] = ns_[end]; K[Symbol("neff_spread_", round(Int, 1000λ))] = spread
        K[Symbol("neff_h025_", round(Int, 1000λ))] = real(arm_mode(λ; h = 0.025)[1][1])
    end
    # EIM cross-check (vertical slabs, then lateral TM slab)
    nr = slab_neff(nc, ns, 1.0, LN_T, λ); nsl = slab_neff(nc, ns, 1.0, LN_SLAB, λ)
    eim = slab_neff(nr, nsl, nsl, RIB_W, λ; pol = :TM)
    say(@sprintf("   effective-index method (1550): rib %.6f / slab %.6f -> %.6f (FD h = 0.01: %.6f, diff %.1e: EIM's usual O(1e-2) error)",
                 nr, nsl, eim, K[:neff_1550], eim - K[:neff_1550]))
    K[:neff_eim_1550] = eim
    # group index
    np_ = real(arm_mode(1.56)[1][1]); nm_ = real(arm_mode(1.54)[1][1]); n0 = real(arm_mode(1.55)[1][1])
    ng = n0 - 1.55 * (np_ - nm_) / 0.02
    say(@sprintf("   group index at 1550 (h = 0.025, ±10 nm): ng = %.4f", ng)); K[:ng_1550] = ng
    n, F, xs, ys, E = arm_mode(1.55)
    lnm = real.(paint_eps(xs, ys, arm_rects(), :air, m -> m === :ln ? 1.0 : 0.0)) .> 0.5
    K[:conf_ln_1550] = power_fraction(F[1], lnm)
    say(@sprintf("   LN power fraction (|Ex|², 1550) %.3f", K[:conf_ln_1550]))
    heatmap(xs, ys, abs.(F[1])'; aspect_ratio = 1, xlabel = "x (um)", ylabel = "y (um)", title = "TFLN rib TE00 |Ex| 1550 nm", c = :viridis)
    plot!([-RIB_W / 2, -RIB_W / 2, RIB_W / 2, RIB_W / 2], [LN_SLAB, LN_T, LN_T, LN_SLAB]; c = :white, label = "")
    hline!([0.0, LN_SLAB]; c = :white, ls = :dash, label = ""); savefig(joinpath(OUT, "modes_te00.png"))
    keys!("modes", Dict(string(k) => v for (k, v) in K)); close(io)
end

# ================================================================ eo
"EO problem at gap g: Γ (formula), dneff/dV (perturbed re-solve), metal loss (dB/cm). h optical, hes electrostatic."
function eo_point(g; λ = 1.55, h = 0.025, hes = 0.05, dx = 0.0)
    rects = arm_rects(; g, dx, si = true)
    # electrostatics (static ε; LN: ε_par along x = c, ε_perp along y)
    xe = collect(-(g / 2 + 18):hes:(g / 2 + 18)); ye = collect(-14.7:hes:12.0)
    es(dir) = m -> m === :ln ? (dir === :x ? EPS_STATIC.ln_par : EPS_STATIC.ln_perp) : m === :sio2 ? EPS_STATIC.sio2 :
                   m === :si ? EPS_STATIC.si : 1.0
    ex = paint_eps(xe, ye, rects, :air, es(:x)); ey = paint_eps(xe, ye, rects, :air, es(:y); harmonic = true)
    tag = paint_tag(xe, ye, rects)
    V = 1.0
    φ = electrostatic(ex, ey, tag, (V, 0.0), hes, hes)
    Exf, _ = efield(φ, hes, hes)                                # V/um, +x from electrode 1 (left, V) to 2
    # optical mode, lossless then with Au
    xs = collect(-(g / 2 + 1.6):h:(g / 2 + 1.6)); ys = collect(-1.6:h:1.9)
    eL = paint_eps(xs, ys, arm_rects(; dx), :air, m -> real(epsopt(λ)(m)))
    n0, F0 = te_modes(eL, h, h, λ)
    eM = paint_eps(xs, ys, rects, :air, epsopt(λ))
    nM, _ = te_modes(eM, h, h, λ; nshift = real(n0[1]))
    fln = real.(paint_eps(xs, ys, arm_rects(; dx), :air, m -> m === :ln ? 1.0 : 0.0))
    Erf = [interp2(xe, ye, Exf, x, y) for x in xs, y in ys]
    Γ = eo_overlap(F0[1], Erf .* fln, trues(size(fln)), V, g)
    # perturbed re-solve: Δε = −n_e⁴ r33 E (E in V/m), ±Vp
    ne = n_ln(λ, :e); Vp = 20.0
    dn = map((+1, -1)) do sgn
        Δ = -ne^4 * R33 * (sgn * Vp) .* Erf .* 1e6 .* fln
        real(te_modes(eL .+ Δ, h, h, λ; nshift = real(n0[1]))[1][1])
    end
    dndV = (dn[1] - dn[2]) / (2Vp)
    (Γ = Γ, dndV = dndV, neff = real(n0[1]), loss = dBcm(imag(nM[1]), λ), xs, ys, F = F0[1], xe, ye, φ)
end
function sec_eo()
    io, say = logger("eo")
    λ = 1.55; ne = n_ln(λ, :e)
    say("# EO overlap and Vπ·L of the X-cut TFLN arm vs electrode gap g (Au 0.8 um on the 0.3 um slab, 8 um wide; push-pull = GSG,")
    say("  one arm per gap). Γ = (g/V)∫_LN E_x,RF |E|²/∫|E|²; Vπ L(pp) = λ g /(2 n_e³ r33 Γ); check: re-solve the mode with Δε = −n_e⁴ r33 E_RF")
    say("  (±20 V) -> Vπ L(pp) = λ / (4 dn_eff/dV). Static ε: LN ∥c 26.7, ⊥c 44.9, SiO2 3.9, Si 11.7 (4.7 um BOX); r33 = 30.9 pm/V (assumption).")
    gs = [3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0]
    rows = []
    for g in gs
        r = eo_point(g)
        vf = vpil_pushpull(λ, g, r.Γ; ne); vr = λ * 1e-6 / (4 * abs(r.dndV)) * 100     # Δn_e < 0 for E ∥ +c
        push!(rows, (g, r.Γ, vf, vr, r.loss))
        say(@sprintf("   g = %4.1f um: Γ = %.4f  Vπ·L(pp) formula %.3f V·cm, re-solve %.3f V·cm (ratio %.4f), Au loss %.3g dB/cm",
                     g, r.Γ, vf, vr, vr / vf, r.loss))
        if g == 5.0
            p1 = heatmap(r.xe, r.ye, r.φ'; aspect_ratio = 1, xlims = (-10, 10), ylims = (-5, 5), title = "φ (V), g = 5 um", c = :balance)
            p2 = heatmap(r.xs, r.ys, abs.(r.F)'; aspect_ratio = 1, title = "TE00 |Ex|", c = :viridis)
            plot(p1, p2; layout = (2, 1), size = (700, 700)); savefig(joinpath(OUT, "eo_fields_g5.png"))
        end
    end
    say("   The two Vπ·L columns differ by n_eff/n_e ≈ 0.88: the Γ formula weights Δn_e = ½n_e³r33E by |E|², the re-solve applies")
    say("   Δε = n_e⁴r33E, i.e. δn_eff = ∫Δε|E|²/(2 n_eff ∫|E|²) in the scalar normalisation. A full-vector power normalisation lies")
    say("   between them; quote the pair as the model range (literature 600 nm X-cut, g ≈ 5 um: 2.2-2.8 V·cm, see summary).")
    G = [r[1] for r in rows]
    p = plot(G, [r[4] for r in rows]; m = :o, label = "Vπ·L push-pull (re-solve)", xlabel = "gap g (um)", ylabel = "V·cm", legend = :topleft)
    plot!(p, G, [r[3] for r in rows]; m = :x, ls = :dash, label = "Vπ·L formula (n_e³ Γ)")
    p2 = twinx(p); plot!(p2, G, [r[5] for r in rows]; m = :d, c = :red, yscale = :log10, ylabel = "Au loss (dB/cm)", label = "metal loss")
    savefig(p, joinpath(OUT, "eo_vpil_gap.png"))
    # lateral electrode misalignment (affects loss balance between the arms)
    say("## electrode lateral misalignment dx at g = 5 um (each arm sees one gap; loss imbalance feeds the MZI crosstalk)")
    loss05 = NaN
    for dx in (0.0, 0.25, 0.5)
        r = eo_point(5.0; dx)
        say(@sprintf("   dx = %.2f um: Γ = %.4f, Au loss %.3g dB/cm", dx, r.Γ, r.loss))
        dx == 0.5 && (loss05 = r.loss)
    end
    i5 = findfirst(==(5.0), G)
    keys!("eo", Dict("gamma_g5" => rows[i5][2], "vpil_pp_g5_resolve" => rows[i5][4], "vpil_pp_g5_formula" => rows[i5][3],
                     "loss_g5" => rows[i5][5], "loss_g3" => rows[1][5], "vpil_pp_g3" => rows[1][4], "vpil_pp_g8" => rows[6][4],
                     "loss_g8" => rows[6][5], "loss_g5_dx05" => loss05))
    close(io)
end

# ================================================================ rf
"GSG on the TFLN stack: signal ws, gaps g, grounds wg, Au 0.8 um on the LN slab; quasi-static C, C0 -> n_RF, Z0."
function gsg_line(g; ws = 15.0, wg = 40.0, h = 0.1, dielectric = true, overclad = 0.0)
    half = ws / 2 + g + wg + 25
    xs = collect(-half:h:half); ys = collect(-40.0:h:40.0)
    r = [Rect(-1e3, 1e3, -1e3, 0.0, :sio2), Rect(-1e3, 1e3, -1e3, -4.7, :si), Rect(-1e3, 1e3, 0.0, LN_SLAB, :ln),
         Rect(-1e3, 1e3, LN_SLAB, LN_SLAB + AU_T + overclad, overclad > 0 ? :sio2 : :air),
         Rect(-ws / 2, ws / 2, LN_SLAB, LN_SLAB + AU_T, :au, 1),
         Rect(-ws / 2 - g - wg, -ws / 2 - g, LN_SLAB, LN_SLAB + AU_T, :au, 2), Rect(ws / 2 + g, ws / 2 + g + wg, LN_SLAB, LN_SLAB + AU_T, :au, 2)]
    es(dir) = m -> !dielectric ? 1.0 : m === :ln ? (dir === :x ? EPS_STATIC.ln_par : EPS_STATIC.ln_perp) : m === :sio2 ? EPS_STATIC.sio2 :
                   m === :si ? EPS_STATIC.si : 1.0
    ex = paint_eps(xs, ys, r, :air, es(:x); ss = 2); ey = paint_eps(xs, ys, r, :air, es(:y); ss = 2, harmonic = true)
    tag = paint_tag(xs, ys, r)
    φ = electrostatic(ex, ey, tag, (1.0, 0.0), h, h)
    capacitance(φ, ex, ey, h, h, 1.0; tag)
end
function sec_rf()
    io, say = logger("rf")
    K = readkeys("modes"); ng = get(K, "ng_1550", 2.3)
    say("# Travelling-wave bandwidth: quasi-static RF index of a GSG line (signal 15 um, grounds 40 um, Au 0.8 um on the LN slab,")
    say("  4.7 um SiO2, high-resistivity Si ε 11.7) from the capacitance with / without dielectrics, n_RF = √(C/C0), Z0 = 1/(c√(C C0)).")
    say("  This is a QUASI-STATIC ESTIMATE (no conductor dispersion, no skin effect, no substrate loss); electrode loss α0 = 0.5")
    say("  dB cm⁻¹ GHz⁻½ is an assumption typical of published TFLN CPWs. Optical group index ng from section modes: " * @sprintf("%.4f", ng))
    rows = []
    for g in (5.0, 8.0)
        C = gsg_line(g); C0 = gsg_line(g; dielectric = false)
        nrf = sqrt(C / C0); Z0 = 1 / (C0 * HP.C0 * nrf)
        push!(rows, (g, nrf, Z0))
        say(@sprintf("   g = %.0f um: C = %.4g pF/cm, C0 = %.4g pF/cm, n_RF = %.4f, Z0 = %.1f Ω, |ng − n_RF| = %.4f", g, C * 1e10, C0 * 1e10, nrf, Z0, abs(ng - nrf)))
    end
    Cc = gsg_line(5.0; overclad = 2.0); C0c = gsg_line(5.0; dielectric = false)
    nrfc = sqrt(Cc / C0c)
    say(@sprintf("   g = 5 um with a 2 um SiO2 overclad (over the electrodes): n_RF = %.4f, Z0 = %.1f Ω, |ng − n_RF| = %.4f", nrfc, 1 / (C0c * HP.C0 * nrfc), abs(ng - nrfc)))
    nrf = rows[1][2]; Δn = abs(ng - nrf)
    say("## 3-dB EO bandwidth (EO S21 −3 dB), g = 5 um, walk-off Δn = $(round(Δn, digits = 4))")
    Ls = (0.5, 1.0, 2.0)
    for L in Ls
        say(@sprintf("   L = %.1f cm: walk-off only %.1f GHz; + electrode loss (0.5 dB/cm/√GHz) %.1f GHz; loss only (Δn = 0) %.1f GHz",
                     L, f3db(L, Δn), f3db(L, Δn; α0 = 0.5), f3db(L, 0.0; α0 = 0.5)))
    end
    fs = range(0.1, 300; length = 300)
    p = plot(xlabel = "f (GHz)", ylabel = "EO response (dB)", ylims = (-10, 1))
    for L in Ls
        plot!(p, fs, [20log10(eo_response(f, L, Δn; α0 = 0.5)) for f in fs]; label = "L = $(L) cm")
    end
    hline!(p, [-3.0]; ls = :dash, c = :gray, label = ""); savefig(joinpath(OUT, "rf_eo_response.png"))
    keys!("rf", Dict("nrf_g5_clad" => nrfc, "f3db_walk_1cm_clad" => f3db(1.0, abs(ng - nrfc)), "nrf_g5" => rows[1][2], "Z0_g5" => rows[1][3], "nrf_g8" => rows[2][2], "ng" => ng, "dn_walkoff" => Δn,
                     "f3db_walk_1cm" => f3db(1.0, Δn), "f3db_loss_1cm" => f3db(1.0, Δn; α0 = 0.5), "f3db_loss_2cm" => f3db(2.0, Δn; α0 = 0.5)))
    close(io)
end

# ================================================================ mzi
function sec_mzi()
    io, say = logger("mzi")
    λ = 1.55; KE = readkeys("eo"); vpil = abs(get(KE, "vpil_pp_g5_resolve", 2.5))
    say("# MZI switch built from two 2x2 couplers (power coupling κ) and the push-pull TFLN arms (g = 5 um, Vπ·L = $(round(vpil, digits = 3)) V·cm)")
    say("## (1) extinction / crosstalk vs splitter imbalance κ = 0.5 + δ (analytic transfer matrix; identical couplers: bar leak = 4δ²)")
    for δ in (0.0, 0.01, 0.02, 0.05, 0.1)
        erb, erc, xt = mzi_extinction(0.5 + δ, 0.5 + δ)
        erb2, erc2, xt2 = mzi_extinction(0.5 + δ, 0.5 - δ)
        say(@sprintf("   δ = %.2f: same-sign couplers ER(bar/cross) = %.1f / %.1f dB, worst crosstalk %.1f dB (4δ² → %.1f dB); opposite-sign: %.1f / %.1f dB, %.1f dB",
                     δ, min(erb, 99), min(erc, 99), xt, δ == 0 ? -Inf : 10log10(4δ^2), min(erb2, 99), min(erc2, 99), xt2))
    end
    say("## (2) arm loss imbalance from electrode misalignment (field transmission t2 = 10^(−ΔαL/20)), ideal couplers")
    loss0 = get(KE, "loss_g5", 0.0); loss1 = get(KE, "loss_g5_dx05", 0.0)
    for L in (1.0, 2.0)
        Δα = abs(loss1 - loss0) * 2        # one arm closer, the other farther: ~2x the one-sided change (linearised)
        t2 = 10^(-Δα * L / 20)
        _, _, xt = mzi_extinction(0.5, 0.5; t2)
        say(@sprintf("   dx = 0.5 um, L = %.0f cm: Δα ≈ %.3g dB/cm -> t2 = %.5f, crosstalk floor %.1f dB", L, Δα, t2, xt))
    end
    say("## (3) static phase error from an arm-width mismatch Δw (mode solver dn_eff/dw, dn_eff/dt) and the bias that cancels it")
    n0 = real(arm_mode(λ)[1][1]); dw = 0.01
    dndw = (real(arm_mode(λ; w = RIB_W + dw)[1][1]) - real(arm_mode(λ; w = RIB_W - dw)[1][1])) / (2dw)
    dndt = (real(arm_mode(λ; t = LN_T + dw)[1][1]) - real(arm_mode(λ; t = LN_T - dw)[1][1])) / (2dw)
    say(@sprintf("   dn_eff/dw = %.4g /um, dn_eff/dt(film) = %.4g /um", dndw, dndt))
    for (L, Δw) in ((1.0, 0.005), (1.0, 0.02), (2.0, 0.02))
        φe = 2π / λ * dndw * Δw * L * 1e4
        say(@sprintf("   L = %.0f cm, Δw = %2.0f nm: Δφ = %.2f rad (%.2f π) -> bias %.2f V at Vπ = %.2f V", L, Δw * 1e3, φe, φe / π,
                     vpil / L * mod(φe, 2π) / π, vpil / L))
    end
    say("## (4) Pockels phase in time-domain compact-4 vs Yee (1D, CW): arm n_eff and n_eff + Δn with Δn = λ/(2 L_sim) (π over L_sim),")
    say("   background index-matched to n_eff (so only the Δn step reflects, r² ~ 4e-6), same grid for both runs")
    say("   compact-4's residual (≤ 7e-4, not monotone in ppw) is the 2nd-order leapfrog time error plus the compact-4 space error, of opposite sign; Yee's is the O(h²) space error")
    Lsim = 100.0; Δn = λ / (2Lsim)
    rows = []
    for sch in (:compact4, :yee2), ppw in (10, 15, 20)
        a0, Lh = arm_phase_1d(n0, Lsim; scheme = sch, ppw, nbg = n0); a1, _ = arm_phase_1d(n0 + Δn, Lsim; scheme = sch, ppw, nbg = n0)   # index-matched: no Fabry-Perot
        dφ = mod(angle(a1 / a0), 2π); φa = 2π / λ * Δn * Lh; push!(rows, (sch, ppw, dφ / φa - 1))
        say(@sprintf("   %-8s ppw %2d: Δφ = %.6f rad, analytic 2πΔn L_h/λ = %.6f (L_h = %.4f um): rel. error %.2e", sch, ppw, dφ, φa, Lh, dφ / φa - 1))
    end
    keys!("mzi", Dict("dndw" => dndw, "dndt" => dndt, "pockels_relerr_c4_ppw15" => rows[2][3], "pockels_relerr_yee_ppw15" => rows[5][3],
                      "xt_delta002" => mzi_extinction(0.52, 0.52)[3], "xt_delta005" => mzi_extinction(0.55, 0.55)[3]))
    close(io)
end

# ================================================================ transition
"Side-view two-supermode Landau-Zener estimate: κ from the minimum splitting, dδ/dz from the isolated-mode detuning."
function lz_sideview(s::TaperSpec, xs)
    h = xs[2] - xs[1]; k0 = 2π / s.λ
    us = range(0, 1; length = 201)
    split = [(n = slab_modes(taper_stack(s, xs, u * s.L), h, s.λ; nmodes = 2)[1]; real(n[1] - n[2])) for u in us]
    i = argmin(split); κ = k0 * split[i] / 2
    # isolated detuning slope at the crossing: SiN alone and LN alone (other layer replaced by SiO2)
    iso(which, u) = begin
        e = taper_stack(s, xs, u * s.L); ns2 = n_sio2(s.λ)^2
        lay = which === :sin ? (s.t_sin + s.gap, s.t_sin + s.gap + s.t_ln) : (0.0, s.t_sin)
        e2 = [lay[1] <= x <= lay[2] ? ns2 : ee for (x, ee) in zip(xs, e)]
        real(slab_modes(e2, h, s.λ)[1][1])
    end
    du = 0.01; u0 = us[i]
    dδdu = k0 * ((iso(:sin, u0 + du) - iso(:ln, u0 + du)) - (iso(:sin, u0 - du) - iso(:ln, u0 - du))) / (2du)
    κ, dδdu, u0
end
"Cross-section (3D) supermodes along the taper with lateral offset dx: minimum splitting κ and isolated detuning slope."
function lz_crosssection(s::TaperSpec, dx; h = 0.03, nu = 13, dδdu = nothing)
    k0 = 2π / s.λ
    xs = collect(-3.0:h:3.0); ys = collect(-1.6:h:(s.t_sin + s.gap + s.t_ln + 1.6))
    y1 = s.t_sin + s.gap
    function eps_at(u; sin = true, ln = true)
        ws, wl = HP.taper_widths(s, u * s.L)
        r = Rect[]
        sin && push!(r, Rect(-ws / 2, ws / 2, 0.0, s.t_sin, :sin))
        ln && push!(r, Rect(-wl / 2 + dx, wl / 2 + dx, y1, y1 + s.t_ln, :ln))
        paint_eps(xs, ys, r, :sio2, m -> real(epsopt(s.λ)(m)); ss = 12)   # fine sub-sampling: a lateral shift must not change the discretised width
    end
    iso(u) = real(te_modes(eps_at(u; ln = false), h, h, s.λ)[1][1]) - real(te_modes(eps_at(u; sin = false), h, h, s.λ)[1][1])
    # crossing of the isolated modes by bisection in u
    a, b = 0.0, 1.0; fa = iso(a)
    for _ in 1:14
        c = (a + b) / 2; fc = iso(c); sign(fc) == sign(fa) ? (a = c; fa = fc) : (b = c)
    end
    uc = (a + b) / 2
    if dδdu === nothing                                     # isolated detuning slope: 5-point fit over uc ± 0.08 (it does not
        uu = uc .+ (-0.08:0.04:0.08)                        # depend on dx; computed once at dx = 0 and passed in)
        dδdu = k0 * slope(collect(uu), [iso(u) for u in uu])
    end
    # minimum supermode splitting near the crossing
    best = Inf
    for u in range(max(uc - 0.06, 0), min(uc + 0.06, 1); length = nu)
        n, _ = te_modes(eps_at(u), h, h, s.λ; nmodes = 2)
        best = min(best, real(n[1] - n[2]))
    end
    k0 * best / 2, dδdu, uc
end
const REFCACHE = Dict{Any, Float64}()
"η of the taper by FDTD, normalised by the y-invariant input-section run (lossless, so one reference per stack, scheme and h)."
function fdtd_eta(s::TaperSpec, h; scheme = :compact4)
    key = (h, scheme, s.t_sin, s.gap, s.t_ln, s.w_sin0, s.w_ln_tip, s.λ)
    pr = get!(() -> taper_fdtd(TaperSpec(; λ = s.λ, t_sin = s.t_sin, gap = s.gap, t_ln = s.t_ln, w_sin0 = s.w_sin0, w_sin_tip = s.w_sin_tip,
                                          w_ln_tip = s.w_ln_tip, w_ln = s.w_ln, L = 5.0), h; scheme, ref = true), REFCACHE, key)
    taper_fdtd(s, h; scheme) / pr
end
function sec_transition()
    io, say = logger("transition")
    s0 = TaperSpec()
    say("# SiN -> TFLN dual taper (side view, lateral effective index per layer, Ez = on-chip TE): SiN $(s0.t_sin) um (w $(s0.w_sin0) -> $(s0.w_sin_tip) um),")
    say("  SiO2 bond gap $(s0.gap) um, LN strip $(s0.t_ln) um (w $(s0.w_ln_tip) -> $(s0.w_ln) um), SiO2 clad, λ = $(s0.λ) um. η = power in the fundamental")
    say("  (LN-like) output mode / power launched in the input (SiN-like) mode. Methods: 2D compact-4 FDTD (MetaFD.FDTD2D), 2D Yee,")
    say("  forward eigenmode expansion (EME, independent), Landau-Zener (two-mode).")
    xs = collect(s0.xlo:0.02:s0.xhi)
    κ, dδdu, u0 = lz_sideview(s0, xs)
    say(@sprintf("   side-view supermodes: κ = %.4f /um at u = %.3f, dδ/du = %.4f /um", κ, u0, dδdu))
    Ls = [5.0, 10.0, 20.0, 40.0, 80.0, 160.0]
    rows = []
    say("## (1) efficiency vs taper length")
    for L in Ls
        s = TaperSpec(L = L)
        eme = taper_eme(s, xs; dy = 0.05)[1]
        t = @elapsed (c4 = fdtd_eta(s, 0.04))
        y4 = L <= 20 ? fdtd_eta(s, 0.04; scheme = :yee2) : NaN
        y2 = L <= 20 ? fdtd_eta(s, 0.02; scheme = :yee2) : NaN
        lz = lz_transfer(κ, dδdu / L)
        push!(rows, (L, c4, y4, y2, eme, lz))
        ys = isfinite(y4) ? @sprintf("Yee h = 0.04 %.5f, h = 0.02 %.5f", y4, y2) : "Yee (run for L ≤ 20 only)"
        say(@sprintf("   L = %5.0f um: FDTD compact-4 (h = 0.04) %.5f | %s | EME %.5f | LZ %.5f | loss c4 %.3f dB  (%.0f s)",
                     L, c4, ys, eme, lz, -10log10(c4), t))
    end
    p = plot(Ls, [-10log10(r[2]) for r in rows]; m = :o, xscale = :log10, yscale = :log10, label = "FDTD compact-4", xlabel = "taper length (um)",
             ylabel = "transition loss (dB)")
    plot!(p, Ls, [-10log10(r[5]) for r in rows]; m = :x, ls = :dash, label = "EME")
    plot!(p, Ls, [-10log10(max(r[6], 1e-12)) for r in rows]; ls = :dot, label = "Landau-Zener")
    sc = filter(r -> isfinite(r[3]), rows); scatter!(p, [r[1] for r in sc], [-10log10(r[3]) for r in sc]; m = :square, label = "Yee h = 0.04")
    savefig(p, joinpath(OUT, "transition_length.png"))
    Ld = 40.0
    say("## (2) vertical tolerance at L = $(Ld) um (EME; FDTD compact-4 at the extremes)")
    tol = []
    for (lab, kw) in (("gap 0.05", (gap = 0.05,)), ("gap 0.15", (gap = 0.15,)), ("gap 0.20", (gap = 0.20,)), ("t_LN 0.57", (t_ln = 0.57,)),
                      ("t_LN 0.63", (t_ln = 0.63,)), ("t_SiN 0.37", (t_sin = 0.37,)), ("t_SiN 0.43", (t_sin = 0.43,)), ("tips +50 nm", (w_sin_tip = 0.2, w_ln_tip = 0.2)))
        s = TaperSpec(; L = Ld, kw...)
        e = taper_eme(s, xs; dy = 0.05)[1]
        f = lab in ("gap 0.20", "t_LN 0.57", "tips +50 nm") ? fdtd_eta(s, 0.04) : NaN
        push!(tol, (lab, e, f))
        say(@sprintf("   %-12s EME %.5f (%.3f dB)  FDTD c4 %s", lab, e, -10log10(e), isnan(f) ? "-" : @sprintf("%.5f", f)))
    end
    i20 = findfirst(r -> r[1] == 20.0, rows); i40 = findfirst(r -> r[1] == 40.0, rows); i5 = 1
    keys!("transition", Dict("eta_c4_L20" => rows[i20][2], "eta_eme_L20" => rows[i20][5], "eta_yee04_L20" => rows[i20][3], "eta_yee02_L20" => rows[i20][4],
                             "eta_c4_L40" => rows[i40][2], "eta_eme_L40" => rows[i40][5], "eta_c4_L5" => rows[i5][2], "eta_eme_L5" => rows[i5][5],
                             "eta_c4_L160" => rows[end][2], "loss_db_L40" => -10log10(rows[i40][2]),
                             "eta_gap020_L40" => tol[3][2], "eta_tln057_L40" => tol[4][2]))
    close(io)
end

function sec_lateral()
    io, say = logger("lateral")
    Ld = 40.0
    say("# SiN -> TFLN taper: lateral misalignment dx of the LN strip over the SiN taper (3D cross-section supermodes, semi-vectorial TE,")
    say("  h = 0.03, ε sub-sampled 12x12). Landau-Zener: κ = half the minimum supermode splitting, dδ/du from the isolated modes;")
    say("  η = 1 − exp(−2π κ² L/|dδ/du|). (The side-view EME / FDTD cannot represent a lateral offset.)")
    lat = []; d0 = nothing
    for dx in (0.0, 0.2, 0.4, 0.6)
        κx, dδx, ux = lz_crosssection(TaperSpec(L = Ld), dx; dδdu = d0)
        d0 = dδx
        push!(lat, (dx, κx, lz_transfer(κx, dδx / Ld), lz_transfer(κx, dδx / 20), dδx))
        say(@sprintf("   dx = %.1f um: κ = %.4f /um (crossing u = %.3f), dδ/du = %.3f /um -> LZ η(L = 40 um) = %.5f, η(20 um) = %.5f", dx, κx, ux, dδx, lat[end][3], lat[end][4]))
    end
    say("   (dx = 0 3D-LZ vs the side-view result of transition.txt measures the lateral-EIM error of the 2D model.)")
    keys!("lateral", Dict("eta_lat0_L40" => lat[1][3], "eta_lat0_L20" => lat[1][4], "eta_lat06_L40" => lat[end][3], "eta_lat06_L20" => lat[end][4],
                          "eta_lat04_L40" => lat[3][3], "kappa_dx0" => lat[1][2], "kappa_dx06" => lat[end][2]))
    close(io)
end

# ================================================================ fiber
"SiN inverse-taper tip mode (TE, t = 0.4 um in SiO2) on a large grid."
function tip_mode(w, λ; t = 0.4, h = 0.06, half = 13.0)
    xs = collect(-half:h:half); ys = collect(-half:h:half)
    E = paint_eps(xs, ys, [Rect(-w / 2, w / 2, -t / 2, t / 2, :sin)], :sio2, m -> real(epsopt(λ)(m)))
    n, F = te_modes(E, h, h, λ; tol = 1e-9, maxit = 150)     # overlaps need ~1e-4; weakly guided tips converge slowly
    real(n[1]), F[1], xs, ys
end
fiber_overlap(F, xs, ys, wf, λ; dx = 0.0, dy = 0.0, z = 0.0, ng = n_sio2(λ)) =
    overlap2d([gauss_field(x - dx, y - dy, wf, z, λ, ng) for x in xs, y in ys], F)
"2D side-view FDTD: Gaussian (waist w at the source plane) in SiO2, a gap, then the tip slab; returns η_FDTD and the 1D overlap."
function edge_fdtd(wtip, wf, gap; λ = 1.55, h = 0.04, dyoff = 0.0, scheme = :compact4, t = 0.4, npml = 20)
    ns = n_sio2(λ); nl = lateral_index(n_sin(λ), ns, wtip, λ)
    half = max(3.2wf, 6.0); xs = collect(-half:h:half); nx = length(xs)
    ysrc = 1.0; yf = ysrc + gap; ylen = yf + 14.0; ny = round(Int, ylen / h) + 1
    # cell average of the thin layer (Ez ∥ layer)
    col_wg = [(o = max(0.0, min(x + h / 2, t / 2) - max(x - h / 2, -t / 2)); ns^2 + (nl^2 - ns^2) * o / h) for x in xs]
    eps = fill(ns^2, nx + 2npml, ny + 2npml, 1)
    for j in 1:ny + 2npml
        y = (j - npml - 1) * h
        y >= yf && (eps[npml+1:npml+nx, j, 1] = col_wg; eps[1:npml, j, 1] .= col_wg[1]; eps[npml+nx+1:end, j, 1] .= col_wg[end])
    end
    run(epsm) = begin
        st = MetaFD.FDTD2D(HP.CPU(), Float64, epsm, h; scheme, periodic_x = false, npml_x = npml, npml_y = npml)
        prof = vcat(zeros(npml), [exp(-((x - dyoff) / wf)^2) for x in xs], zeros(npml))
        jsrc = npml + 1 + round(Int, ysrc / h); jout = npml + 1 + round(Int, (yf + 10.0) / h); jref = npml + 1 + round(Int, (yf - 0.3) / h)
        ω = 2π / λ; ramp = 12.0; nper = 10
        T = 2ramp + (ylen + 4) * 1.6 + nper * λ; nst = ceil(Int, T / st.dt); nw = ceil(Int, nper * λ / st.dt)
        bo = zeros(ComplexF64, size(epsm, 1)); br = zeros(ComplexF64, size(epsm, 1))   # (names distinct from the outer ao / ar)
        for k in 1:nst
            tt = st.t; env = 0.5 * (1 + tanh((tt - ramp) / (ramp / 4)))
            add_line_source!(st, prof, jsrc, env * sin(ω * tt)); step!(st)
            if k > nst - nw
                bo .+= view(st.Ez, :, jout, 1) .* cis(ω * st.t); br .+= view(st.Ez, :, jref, 1) .* cis(ω * st.t)
            end
        end
        bo, br
    end
    ao = run(eps)[1]
    ar = run(fill(ns^2, size(eps)))[2]                   # reference: uniform SiO2, field just before the facet plane
    nm, Ψ = slab_modes(eps[:, end-npml-5, 1], h, λ)
    Pm = real(nm[1]) * (2π / λ) * abs2(sum(ao .* Ψ[:, 1]) * h)
    # beam power by angular spectrum: Σ Re(k_y) |Ê_k|² h/N (same normalisation as β|a|²)
    N = length(ar); kx = 2π .* [k <= N ÷ 2 ? k - 1 : k - 1 - N for k in 1:N] ./ (N * h)
    ky = real.(sqrt.(complex.((2π * ns / λ)^2 .- kx .^ 2)))
    Ek = MetaFD.FFTW.fft(ar)
    Pb = sum(ky .* abs2.(Ek)) * h / N
    # 1D overlap prediction (Gaussian at the facet after the gap, offset dyoff) with the same slab mode, Fresnel-free (Δn small)
    xg = (collect(1:size(eps, 1)) .- npml .- 1) .* h .- half
    G = [gauss_field(x - dyoff, 0.0, wf, gap, λ, ns) for x in xg]
    ov = abs2(sum(G .* Ψ[:, 1])) / (sum(abs2, G) * sum(abs2, Ψ[:, 1]))
    Pm / Pb, ov
end
function sec_fiber()
    io, say = logger("fiber")
    say("# SP-PKG-type fiber interface modelled as butt (edge) coupling to a SiN inverse taper (t = 0.4 um, SiO2 clad), index-matched gap")
    say("  (n = n_SiO2, no Fresnel loss). SkyWater states SP-PKG uses tapered-fiber interfaces and gives only '< 0.5 dB' (Quantum Solutions")
    say("  page) / '< 0.2 dB in visible bands' (press); their structure is not public, so this is the generic inverse-taper edge coupler.")
    say("  Fibers: SMF-28-like (Marcuse w(λ), core 8.2 um, index-step NA 0.12 -> datasheet MFD) and a tapered/lensed fiber with MFD 3.0 um at 1550 (assumption).")
    λ = 1.55; wS = marcuse_w(λ); wT = 1.5
    say(@sprintf("   SMF mode-field diameter at 1310 / 1550 nm: %.2f / %.2f um (Corning SMF-28: 9.2 / 10.4)", 2marcuse_w(1.31), 2wS))
    say("## (1) coupling loss vs tip width at 1550 nm (2D cross-section overlap)")
    tips = [0.10, 0.12, 0.15, 0.18, 0.22, 0.27, 0.33, 0.40, 0.50]
    res = []
    edge(F) = (m = abs2.(F); fr = falses(size(m)); k = 17; fr[1:k, :] .= true; fr[end-k+1:end, :] .= true; fr[:, 1:k] .= true; fr[:, end-k+1:end] .= true;
               sum(m[fr]) / sum(m))                   # power within 1 um of the ±13 um Dirichlet box
    for w in tips
        n, F, xs, ys = tip_mode(w, λ)
        lS = -10log10(fiber_overlap(F, xs, ys, wS, λ)); lT = -10log10(fiber_overlap(F, xs, ys, wT, λ))
        ok = n > n_sio2(λ) && edge(F) < 1e-3
        push!(res, (w, n, ok ? lS : Inf, ok ? lT : Inf))
        say(@sprintf("   tip %.2f um: neff %.5f (n_SiO2 %.5f), box-edge power %.1e%s, loss SMF %.3f dB, tapered fiber (MFD 3 um) %.3f dB",
                     w, n, n_sio2(λ), edge(F), ok ? "" : " NOT CONFINED in the ±13 um box: excluded (box-mode artefact)", lS, lT))
    end
    iS = argmin([r[3] for r in res]); iT = argmin([r[4] for r in res])
    okr = filter(r -> isfinite(r[3]), res)
    plot([r[1] for r in okr], [r[3] for r in okr]; m = :o, label = "SMF-28 (MFD 10.4 um)", xlabel = "SiN tip width (um)", ylabel = "coupling loss (dB)")
    plot!([r[1] for r in okr], [r[4] for r in okr]; m = :s, label = "tapered fiber (MFD 3 um)"); savefig(joinpath(OUT, "fiber_tip.png"))
    say("   grid/box check: h = 0.05 in a ±8 um box gave 0.411 dB (tapered, 0.33 um tip) vs h = 0.06, ±13 um used here: ±0.04 dB model uncertainty.")
    say("   A single 0.4-um SiN tip that stays confined cannot reach the 10.4 um SMF mode; SkyWater's '< 0.5 dB' is consistent with a tapered fiber.")
    say("## (2) offsets at the best tips (SMF: $(tips[iS]) um; tapered fiber: $(tips[iT]) um)")
    K = Dict{String, Any}("tip_best_smf" => tips[iS], "loss_smf_best" => res[iS][3], "tip_best_tf" => tips[iT], "loss_tf_best" => res[iT][4])
    for (lab, w, wf) in (("SMF", tips[iS], wS), ("tapered", tips[iT], wT))
        _, F, xs, ys = tip_mode(w, λ)
        l0 = -10log10(fiber_overlap(F, xs, ys, wf, λ))
        for d in (0.5, 1.0, 2.0)
            lx = -10log10(fiber_overlap(F, xs, ys, wf, λ; dx = d)); ly = -10log10(fiber_overlap(F, xs, ys, wf, λ; dy = d))
            say(@sprintf("   %-8s lateral %.1f um: x (in-plane) %.3f dB, y (vertical) %.3f dB (+%.3f / +%.3f over aligned)", lab, d, lx, ly, lx - l0, ly - l0))
        end
        for z in (2.0, 5.0, 10.0, 20.0)
            lz = -10log10(fiber_overlap(F, xs, ys, wf, λ; z))
            say(@sprintf("   %-8s gap %4.1f um (index-matched): %.3f dB", lab, z, lz))
        end
        # 1 dB lateral tolerance radius (x)
        d1 = 0.0; while -10log10(fiber_overlap(F, xs, ys, wf, λ; dx = d1)) - l0 < 1.0 && d1 < 10; d1 += 0.05; end
        say(@sprintf("   %-8s +1 dB lateral tolerance ±%.2f um", lab, d1)); K["tol1db_" * lab] = d1
    end
    say("## (3) wavelength 1260-1625 nm at the 1550-nm-optimal tips (fiber w(λ) by Marcuse; the tapered fiber MFD scaled ∝ λ)")
    λs = [1.26, 1.31, 1.36, 1.45, 1.55, 1.565, 1.625]; wl = []
    for l in λs
        _, F, xs, ys = tip_mode(tips[iS], l); a = -10log10(fiber_overlap(F, xs, ys, marcuse_w(l), l))
        _, F2, xs2, ys2 = tip_mode(tips[iT], l); b = -10log10(fiber_overlap(F2, xs2, ys2, wT * l / 1.55, l))
        push!(wl, (l, a, b)); say(@sprintf("   λ = %.3f um: SMF %.3f dB, tapered fiber %.3f dB%s", l, a, b, edge(F) < 1e-3 ? "" : @sprintf(" (SMF-tip mode box-edge power %.1e: box-limited)", edge(F))))
    end
    plot([r[1] for r in wl], [r[2] for r in wl]; m = :o, label = "SMF-28, tip $(tips[iS]) um", xlabel = "λ (um)", ylabel = "coupling loss (dB)")
    plot!([r[1] for r in wl], [r[3] for r in wl]; m = :s, label = "tapered fiber, tip $(tips[iT]) um"); savefig(joinpath(OUT, "fiber_wavelength.png"))
    K["loss_smf_1260"] = wl[1][2]; K["loss_smf_1625"] = wl[end][2]; K["loss_tf_1260"] = wl[1][3]; K["loss_tf_1625"] = wl[end][3]
    say("## (4) 2D compact-4 FDTD (side view, vertical cut; tip slab with the lateral effective index) vs the 1D overlap of the same")
    say("   slab mode with the diffracted Gaussian. Checks the overlap + no-reflection + paraxial-gap model the 3D numbers use.")
    rows = []
    for (lab, w, wf, gap, off) in (("SMF", tips[iS], wS, 1.0, 0.0), ("SMF", tips[iS], wS, 10.0, 0.0), ("SMF", tips[iS], wS, 1.0, 1.0),
                                   ("tapered", tips[iT], wT, 1.0, 0.0), ("tapered", tips[iT], wT, 5.0, 0.0), ("tapered", tips[iT], wT, 1.0, 0.5))
        ηf, ov = edge_fdtd(w, wf, gap; dyoff = off)
        push!(rows, (ηf, ov))
        say(@sprintf("   %-8s tip %.2f gap %4.1f off %.1f: FDTD %.4f (%.3f dB), overlap %.4f (%.3f dB), ratio %.4f", lab, w, gap, off, ηf, -10log10(ηf), ov, -10log10(ov), ηf / ov))
    end
    ηy, ovy = edge_fdtd(tips[iT], wT, 1.0; scheme = :yee2)
    say(@sprintf("   Yee h = 0.04 (tapered, gap 1): FDTD %.4f vs overlap %.4f (ratio %.4f)", ηy, ovy, ηy / ovy))
    K["fdtd_ratio_max_dev"] = maximum(abs(r[1] / r[2] - 1) for r in rows)
    keys!("fiber", K); close(io)
end

# ================================================================ nonlinear
function sec_nonlinear()
    io, say = logger("nonlinear")
    say("# Nonlinear limits. Waveguide coupled-mode theory (CMT) with mode-solver parameters, validated against the 1D compact-4")
    say("  χ2/χ3 FDTD (MetaFD.NLMaxwell1D) of an effective-waveguide medium with the same n_eff(1550) and n_eff(775).")
    λ = 1.55
    n1, F1, xs, ys, _ = arm_mode(λ); n2, F2, _, _, _ = arm_mode(λ / 2)
    KM = readkeys("modes")                             # Richardson-extrapolated n_eff (section modes) set Δk; fields at h = 0.025
    n1 = get(KM, "neff_1550", real(n1[1])); n2 = get(KM, "neff_775", real(n2[1])); h = xs[2] - xs[1]
    lnm = real.(paint_eps(xs, ys, arm_rects(), :air, m -> m === :ln ? 1.0 : 0.0)) .> 0.5
    ia = inv_aovl(F1[1], F2[1], lnm, h, h); Aeff = aeff_kerr(F1[1], lnm, h, h)
    η0 = shg_eta0(λ, n1, n2, ia)                       # 1/(W m²)
    Δk = 2π / (λ * 1e-6) * 2 * (n1 - n2)               # 2β1 − β2 (1/m)
    k1 = 2π / λ * n1; k2 = 4π / λ * n2; nsv = 2k2 / (2k1 + k2)   # non-SVEA factor (1D Green's function, see svea_chi2)
    say(@sprintf("## TFLN arm: n_eff(1550) = %.5f, n_eff(775) = %.5f, Δk = %.4g /um (Lc = π/|Δk| = %.3f um), 1/A_ovl = %.4f /um², A_eff(Kerr, LN) = %.4f um²",
                 n1, n2, Δk * 1e-6, π / abs(Δk) * 1e6, ia, Aeff))
    say(@sprintf("   un-poled SHG (d33 = 25.2 pm/V, TE00 -> TE00): η0 = %.4g %%/(W cm²) [phase-matched equivalent]; bounded by Δk: P2/P1 ≤ η0 P1 (2/Δk)²", η0 * 100 / 1e4))
    γc = η0 / abs(Δk) * nsv                            # cascaded phase rate (rad/(W m)), sign: self-defocusing for Δk < 0
    γk = 2π * N2.ln / (λ * 1e-6 * Aeff * 1e-12)
    say(@sprintf("   cascaded χ2: γ_casc = η0/|Δk| × %.4f (non-SVEA) = %.4g /(W m) (%s), Kerr γ_LN = %.4g /(W m) (n2 = 1.8e-19 m²/W)",
                 nsv, γc, Δk < 0 ? "self-defocusing" : "self-focusing", γk))
    say("## (1) FDTD vs CMT (effective-waveguide 1D medium; normalised χ2 = 0.05, |A| ≈ 1, so χ2 E ~ 1% of ε: a numerical check, not a device run)")
    lin = nl1d(; n1, n2, χ2 = 0.0); res = Dict{Symbol, Any}(); pl = nothing
    for sch in (:compact4, :yee2)
        l = sch === :compact4 ? lin : nl1d(; n1, n2, χ2 = 0.0, scheme = sch)
        r = nl1d(; n1, n2, scheme = sch)
        A1 = abs(l.a1[1])
        z, c1, c2 = svea_chi2(A1, 2π / λ, n1, n2, r.n0, 0.05, 0.0, 60.0; nz = 6000)
        _, s1, s2 = svea_chi2(A1, 2π / λ, n1, n2, r.n0, 0.05, 0.0, 60.0; nz = 6000, nonsvea = false)
        idx = [round(Int, d / 60 * 6000) + 1 for d in r.dz]
        φf = angle.(r.a1 ./ l.a1); φc = angle.(c1[idx] ./ A1); φs = angle.(s1[idx] ./ A1)
        rs = slope(r.dz, φf) / slope(r.dz, φc); rss = slope(r.dz, φf) / slope(r.dz, φs)
        shr = maximum(abs.(r.a2)) / maximum(abs.(c2))
        res[sch] = (rs, rss, shr)
        say(@sprintf("   %-8s cascaded-phase slope FDTD/CMT = %.4f (SVEA-only CMT: %.4f); SH peak |a2| FDTD/CMT = %.4f; Newton failures %d",
                     sch, rs, rss, shr, r.fails))
        if sch === :compact4
            p1 = plot(r.dz, φf; m = :o, label = "FDTD compact-4", xlabel = "z in χ2 region (um)", ylabel = "FF nonlinear phase (rad)")
            plot!(p1, z, angle.(c1 ./ A1); label = "CMT (+ non-SVEA)"); plot!(p1, z, angle.(s1 ./ A1); ls = :dash, label = "SVEA CMT")
            p2 = plot(r.dz, abs.(r.a2); m = :o, label = "FDTD", xlabel = "z (um)", ylabel = "|a2|"); plot!(p2, z, abs.(c2); label = "CMT")
            pl = (p1, p2)
        else
            plot!(pl[2], r.dz, abs.(r.a2); m = :x, label = "FDTD Yee")
        end
    end
    plot(pl...; layout = (2, 1), size = (700, 700)); savefig(joinpath(OUT, "nonlinear_fdtd_cmt.png"))
    # Kerr check (energy-conserving χ3 law)
    lk = nl1d(; n1, n2, χ2 = 0.0, χ3 = 0.0); rk = nl1d(; n1, n2, χ2 = 0.0, χ3 = 0.01, kerr = :energy)
    A1 = abs(lk.a1[1]); φk = angle.(rk.a1 ./ lk.a1)
    φth = 3 * (2π / λ) * 0.01 * A1^2 / (8n1)
    say(@sprintf("   Kerr (χ3 = 0.01, energy law): SPM slope FDTD %.6f rad/um vs CMT 3ωχ3|A|²/(8n) = %.6f (ratio %.4f)", slope(rk.dz, φk), φth, slope(rk.dz, φk) / φth))
    res[:kerr] = slope(rk.dz, φk) / φth
    say("## (2) device thresholds (CW). Tolerances: |φ_NL| = 0.1 rad, SHG −30 dB")
    Pshg = 1e-3 * (Δk / 2)^2 / η0
    _, cA1, cA2 = cmt_shg(Pshg, η0, Δk, 2e-4; nz = 20000)
    say(@sprintf("   TFLN arm SHG: P1 for P2/P1 = −30 dB (worst case over length) = %.4g W; CMT check at that power: max P2/P1 over 200 um = %.3g", Pshg, maximum(abs2.(cA2)) / Pshg))
    K = Dict{String, Any}("eta0_pct_Wcm2" => η0 * 100 / 1e4, "dk_per_um" => Δk * 1e-6, "Lc_um" => π / abs(Δk) * 1e6, "aeff_ln" => Aeff,
                          "gamma_casc" => γc, "gamma_kerr_ln" => γk, "P_shg_m30dB_W" => Pshg, "fdtd_cmt_phase_c4" => res[:compact4][1],
                          "fdtd_cmt_phase_yee" => res[:yee2][1], "fdtd_cmt_phase_svea_c4" => res[:compact4][2], "fdtd_cmt_sh_c4" => res[:compact4][3],
                          "fdtd_cmt_sh_yee" => res[:yee2][3], "fdtd_kerr_ratio" => res[:kerr], "nonsvea_factor" => nsv)
    for L in (1.0, 2.0)
        Pφ = 0.1 / (abs(γk - γc) * L * 1e-2)
        _, a1L, _ = cmt_shg(Pφ, η0, Δk, L * 1e-2; nz = 400000)
        φcmt = angle(a1L[end] / a1L[1]) * nsv
        say(@sprintf("   TFLN arm L = %.0f cm: P(|φ_casc + φ_Kerr| = 0.1 rad) = %.3g W (cascade %.3g, Kerr %.3g rad/(W m) of opposite sign); CMT ODE φ_casc at that P = %.4f rad vs η0PL/Δk·f = %.4f",
                     L, Pφ, γc, γk, φcmt, -γc * Pφ * L * 1e-2))
        K["P_phi01_tfln_$(round(Int, L))cm"] = Pφ
    end
    # SiN routing section and the transition region
    for (lab, w, t, mat, n2m, Ls) in (("SiN 1.5x0.4", 1.5, 0.4, :sin, N2.sin, (1.0, 10.0)), ("SiN 1.0x0.8 (thick)", 1.0, 0.8, :sin, N2.sin, (1.0, 10.0)))
        hh = 0.025; xs2 = collect(-3:hh:3); ys2 = collect(-2.5:hh:2.5)
        E = paint_eps(xs2, ys2, [Rect(-w / 2, w / 2, -t / 2, t / 2, mat)], :sio2, m -> real(epsopt(λ)(m)))
        _, F = te_modes(E, hh, hh, λ)
        A = aeff_kerr(F[1], E .> n_sio2(λ)^2 + 0.1, hh, hh); γ = 2π * n2m / (λ * 1e-6 * A * 1e-12)
        say(@sprintf("   %-20s A_eff = %.3f um², γ = %.3g /(W m): P(0.1 rad) = %.3g W over %.0f cm, %.3g W over %.0f cm", lab, A, γ, 0.1 / (γ * Ls[1] * 1e-2), Ls[1], 0.1 / (γ * Ls[2] * 1e-2), Ls[2]))
        K["P_phi01_sin_$(replace(lab, r"[^0-9a-z]" => ""))_1cm"] = 0.1 / (γ * Ls[1] * 1e-2)
    end
    # Si wire (not part of SP90 as published; reference only): Kerr + TPA + FCA
    hh = 0.02; xs3 = collect(-1.5:hh:1.5); ys3 = collect(-1.2:hh:1.2)
    E = paint_eps(xs3, ys3, [Rect(-0.25, 0.25, -0.11, 0.11, :si)], :sio2, m -> real(epsopt(λ)(m)))
    _, F = te_modes(E, hh, hh, λ)
    A = aeff_kerr(F[1], E .> 4.0, hh, hh) * 1e-12; γ = 2π * N2.si / (λ * 1e-6 * A); β = 0.8e-11   # 0.8 cm/GW
    say(@sprintf("   Si 500x220 nm (reference, NOT an SP90 layer): A_eff = %.4f um², γ = %.3g /(W m), β_TPA = 0.8 cm/GW, σ_FCA = 1.45e-21 m², τ = 1 ns (assumptions)", A * 1e12, γ))
    for L in (1e-3, 1e-2)
        P01 = 0.1 / (γ * L)
        Pout, φ = cmt_kerr_tpa(P01, L; γ, βtpa = β, aeff = A)
        f(P) = -10log10(cmt_kerr_tpa(P, L; γ, βtpa = β, aeff = A)[1] / P) - 0.1
        a, b = 1e-4, 10.0; for _ in 1:80; c = sqrt(a * b); f(c) > 0 ? (b = c) : (a = c); end
        say(@sprintf("     L = %4.1f mm: P(φ = 0.1 rad, Kerr only) = %.3g W, where TPA+FCA loss is %.2f dB; P(nonlinear loss 0.1 dB) = %.3g W", L * 1e3, P01, -10log10(Pout / P01), a))
        K["P_si_loss01dB_$(round(Int, L * 1e3))mm"] = a
    end
    keys!("nonlinear", K); close(io)
end

# ================================================================ thermal
function sec_thermal()
    io, say = logger("thermal")
    λ = 1.55
    say("# Thermo-optic sensitivity (mode solver with perturbed indices; dn/dT: LN n_e 3.34e-5, SiO2 0.95e-5, Si3N4 2.45e-5 /K)")
    n0 = real(arm_mode(λ)[1][1]); d = 1e-3
    gl = (real(arm_mode(λ; dn_ln = d)[1][1]) - n0) / d; go = (real(arm_mode(λ; dn_ox = d)[1][1]) - n0) / d
    dndT = gl * DNDT.ln_e + go * DNDT.sio2
    say(@sprintf("   TFLN arm: ∂n_eff/∂n_e = %.4f, ∂n_eff/∂n_SiO2 = %.4f -> dn_eff/dT = %.4g /K", gl, go, dndT))
    for L in (1.0, 2.0)
        say(@sprintf("   L = %.0f cm: arm-to-arm ΔT for 0.1 rad = %.3g K; for π = %.3g K (balanced MZI: common-mode T cancels to first order)",
                     L, 0.1 * λ / (2π * dndT * L * 1e4), λ / (2 * dndT * L * 1e4)))
    end
    say("   Pyroelectric field (scripts/82_ln_phonon.jl, uncompensated X-cut): Δn_e ≈ 5e-5 per K of uniform ΔT, i.e. ~1.5x dn_e/dT itself,")
    say("   so temperature steps also bias the switch through the EO effect until the surface charge relaxes.")
    say("## DC drift and photorefraction (LITERATURE, not computed here)")
    say("   * DC bias drift: X-cut TFLN MZMs relax under DC bias (charge redistribution in the LN / SiO2 / interfaces), with time constants")
    say("     from seconds to hours; the commonly reported mitigations are AC/thermal (heater) biasing or removing the oxide cladding.")
    say("     See e.g. Holzgrafe et al., Opt. Express 32, 3619 (2024) ('relaxation of the electro-optic response in thin-film LN').")
    say("   * Photorefraction: optical-intensity-dependent index change with slow dynamics in TFLN resonators; relevant for high-Q filters")
    say("     more than for MZI switches at mW powers; MgO doping and annealing reduce it (e.g. Xu et al., Opt. Express 29, 5497 (2021)).")
    say("   * Consequence for an SP90-type switch: plan a thermo-optic bias heater per MZI (SkyWater lists heaters in SP-CORE) and closed-loop bias.")
    say("   (These citations are given from the literature as commonly cited; they were not re-verified in this run.)")
    keys!("thermal", Dict("dneff_dT" => dndT, "dT_01rad_1cm" => 0.1 * λ / (2π * dndT * 1e4), "dndne" => gl, "dndnox" => go)); close(io)
end

# ================================================================ III-V
function sec_iiiv()
    io, say = logger("iiiv")
    λ = 1.55
    say("# III-V (In0.53Ga0.47As, α = 6.8e3 /cm, n 3.59: assumption) absorber, 0.2 um thick, 2 um wide, bonded over the SiN 1.5x0.4 waveguide")
    say("  with a SiO2 spacer s. Modal absorption from the mode solver (Im n_eff), responsivity R = η_i (qλ/hc)(1 − e^{−αL}), η_i = 0.9.")
    say("  III-V modulators (EAM / QCSE) need band-structure (field-dependent absorption) models: out of scope for these Maxwell solvers.")
    K = Dict{String, Any}()
    for s in (0.05, 0.1, 0.2, 0.3)
        hh = 0.02; xs = collect(-3:hh:3); ys = collect(-2.0:hh:(0.2 + s + 0.2 + 1.5))
        r = [Rect(-0.75, 0.75, -0.2, 0.2, :sin), Rect(-1.0, 1.0, 0.2 + s, 0.4 + s, :ingaas)]
        Ec = paint_eps(xs, ys, r, :sio2, epsopt(λ))
        nref = real(te_modes(paint_eps(xs, ys, r[1:1], :sio2, m -> real(epsopt(λ)(m))), hh, hh, λ)[1][1])
        n, F = te_modes(Ec, hh, hh, λ; nshift = nref)
        α = 4π * imag(n[1]) / (λ * 1e-4)                  # 1/cm (power)
        L90 = log(10) / α * 1e4                           # um for 90 % absorption
        R(L) = 0.9 * QE * λ * 1e-6 / (HPL * C0) * (1 - exp(-α * L * 1e-4))
        say(@sprintf("   s = %.2f um: n_eff = %.4f + %.3e i, α_mode = %.4g /cm, L(90%%) = %.1f um, R(L = 20 um) = %.3f A/W, R(L90) = %.3f A/W", s, real(n[1]), imag(n[1]), α, L90, R(20.0), R(L90)))
        K["L90_s$(round(Int, 100s))"] = L90
    end
    keys!("iiiv", K); close(io)
end

# ================================================================ summary
function sec_summary()
    io, say = logger("summary")
    M = readkeys("modes"); E = readkeys("eo"); R = readkeys("rf"); Z = readkeys("mzi"); T = readkeys("transition"); F = readkeys("fiber"); LT = readkeys("lateral")
    N = readkeys("nonlinear"); H = readkeys("thermal"); V = readkeys("iiiv")
    g(d, k, f = "%.4g") = haskey(d, k) ? Printf.format(Printf.Format(f), d[k]) : "n/a"
    say("# SkyWater SP90-class SiN + TFLN heterogeneous platform: MetaFD analysis (scripts/88_skywater_tfln.jl)")
    say("## Sources: what is public")
    say("  SkyWater (skywatertechnology.com/sp90-photonics, /quantum-solutions, /onramp; releases 8 Sep and 27 Oct 2026):")
    say("   * SP90 = 200 mm SiN platform, 400-2000+ nm, multiple SiN layers / thicknesses; SP-CORE (bends, splitters, crossings, rings,")
    say("     MZIs, heaters, edge couplers); SP-NLO (TFLN for nonlinear conversion and EO modulation); SP-LAS (III-V gain, monitor PDs,")
    say("     modulators); SP-PKG (tapered-fiber interfaces); also SP-NBN, SP-DIA. Advanced packaging: '< 0.5 dB' fiber coupling (Quantum")
    say("     Solutions page); press reports '< 0.2 dB in visible bands' for SP-PKG (not found on a SkyWater page).")
    say("   * OnRamp: selected companies get engineering support and early (paid, low-volume) SP90 prototype access from development runs.")
    say("   * NOT public: any SP90 waveguide loss, SiN thickness/index, TFLN thickness/etch, Vπ, EO bandwidth, III-V device numbers.")
    say("     No Si (SOI) layer is described for SP90. Every device number below is therefore computed from stated ASSUMPTIONS.")
    say("## Key numbers (assumed geometry: X-cut LN 600/300 nm rib 1.2 um, Au 0.8 um, SiN 400 nm, λ = 1550 nm)")
    say("  | quantity | value | method / cross-check |")
    say("  |---|---|---|")
    say("  | TFLN TE00 n_eff (1550 / 775), ng | " * g(M, "neff_1550", "%.4f") * " / " * g(M, "neff_775", "%.4f") * ", " * g(M, "ng_1550", "%.3f") *
        " | FD mode solver (h = 0.01, ±" * g(M, "neff_spread_1550", "%.0e") * "); slab / transfer-matrix checks in modes.txt |")
    say("  | EO overlap Γ (g = 5 um) | " * g(E, "gamma_g5", "%.3f") * " | Laplace + mode solver |")
    say("  | Vπ·L push-pull, g = 3 / 5 / 8 um | " * g(E, "vpil_pp_g3", "%.2f") * " / " * g(E, "vpil_pp_g5_resolve", "%.2f") * " / " * g(E, "vpil_pp_g8", "%.2f") *
        " V·cm | perturbed re-solve; Γ formula " * g(E, "vpil_pp_g5_formula", "%.2f") * " V·cm at 5 um |")
    say("  | Au electrode optical loss, g = 3 / 5 / 8 um | " * g(E, "loss_g3", "%.3g") * " / " * g(E, "loss_g5", "%.3g") * " / " * g(E, "loss_g8", "%.3g") * " dB/cm | complex-ε mode solver (TM transfer-matrix check) |")
    say("  | n_RF (quasi-static, g = 5), Z0 | " * g(R, "nrf_g5", "%.3f") * ", " * g(R, "Z0_g5", "%.1f") * " Ω | capacitance ratio (CPS conformal-map check in tests) |")
    say("  | EO 3-dB bandwidth, 1 cm (walk-off only / + 0.5 dB/cm/√GHz) | " * g(R, "f3db_walk_1cm", "%.0f") * " / " * g(R, "f3db_loss_1cm", "%.0f") * " GHz | quasi-static ESTIMATE |")
    say("  | MZI crosstalk, splitter δ = 0.02 / 0.05 | " * g(Z, "xt_delta002", "%.1f") * " / " * g(Z, "xt_delta005", "%.1f") * " dB | transfer matrix (4δ²) |")
    say("  | arm-width sensitivity dn_eff/dw | " * g(Z, "dndw", "%.4f") * " /um | mode solver |")
    say("  | Pockels phase error, 1D time domain ppw 15 (compact-4 / Yee) | " * g(Z, "pockels_relerr_c4_ppw15", "%.1e") * " / " * g(Z, "pockels_relerr_yee_ppw15", "%.1e") * " | vs analytic 2πΔn L_h/λ |")
    say("  | SiN->TFLN taper η, L = 5 / 20 / 40 / 160 um | " * g(T, "eta_c4_L5", "%.4f") * " / " * g(T, "eta_c4_L20", "%.4f") * " / " * g(T, "eta_c4_L40", "%.5f") * " / " * g(T, "eta_c4_L160", "%.5f") *
        " | 2D compact-4 FDTD; EME " * g(T, "eta_eme_L5", "%.4f") * " / " * g(T, "eta_eme_L20", "%.4f") * " / " * g(T, "eta_eme_L40", "%.5f") * " |")
    say("  | taper L = 20 um: Yee h = 0.04 / 0.02 | " * g(T, "eta_yee04_L20", "%.5f") * " / " * g(T, "eta_yee02_L20", "%.5f") * " | second-order cross-check |")
    say("  | taper tolerance (L = 40): gap 0.2 um / t_LN 570 nm / lateral 0.6 um | " * g(T, "eta_gap020_L40", "%.4f") * " / " * g(T, "eta_tln057_L40", "%.4f") * " / " * g(LT, "eta_lat06_L40", "%.4f") * " | EME / 3D-LZ (aligned 3D-LZ " * g(LT, "eta_lat0_L40", "%.5f") * ") |")
    say("  | fiber edge coupling, best tip: SMF-28 / tapered fiber (MFD 3) | " * g(F, "loss_smf_best", "%.2f") * " dB @ " * g(F, "tip_best_smf", "%.2f") * " um / " *
        g(F, "loss_tf_best", "%.2f") * " dB @ " * g(F, "tip_best_tf", "%.2f") * " um | 2D overlap; FDTD/overlap max dev " * g(F, "fdtd_ratio_max_dev", "%.2g") * " |")
    say("  | fiber coupling 1260 / 1625 nm (SMF) | " * g(F, "loss_smf_1260", "%.2f") * " / " * g(F, "loss_smf_1625", "%.2f") * " dB | fixed 1550-optimal tip |")
    say("  | +1 dB lateral tolerance SMF / tapered | ±" * g(F, "tol1db_SMF", "%.2f") * " / ±" * g(F, "tol1db_tapered", "%.2f") * " um | overlap |")
    say("  | un-poled SHG: η0, Lc | " * g(N, "eta0_pct_Wcm2", "%.0f") * " %/W/cm² (if phase matched), Lc = " * g(N, "Lc_um", "%.2f") * " um | mode overlap |")
    say("  | P for SHG = −30 dB in the arm | " * g(N, "P_shg_m30dB_W", "%.3g") * " W | CMT (bounded by Δk) |")
    say("  | P for |φ_NL| = 0.1 rad, TFLN arm 1 / 2 cm | " * g(N, "P_phi01_tfln_1cm", "%.3g") * " / " * g(N, "P_phi01_tfln_2cm", "%.3g") * " W | cascade − Kerr (they nearly cancel; each alone: " *
        @sprintf("%.1f / %.1f W at 1 cm", 0.1 / (N["gamma_casc"] * 0.01), 0.1 / (N["gamma_kerr_ln"] * 0.01)) * ", so the cancellation is fragile) |")
    say("  | P for 0.1 rad, SiN 1.5x0.4, 1 cm | " * g(N, "P_phi01_sin_i15x04_1cm", "%.3g") * " W | Kerr |")
    say("  | Si 500x220 reference: P for 0.1 dB TPA+FCA loss, 1 mm | " * g(N, "P_si_loss01dB_1mm", "%.3g") * " W | CMT (not an SP90 layer) |")
    say("  | FDTD/CMT cascaded phase, compact-4 / Yee (SVEA-only CMT) | " * g(N, "fdtd_cmt_phase_c4", "%.4f") * " / " * g(N, "fdtd_cmt_phase_yee", "%.4f") * " (" * g(N, "fdtd_cmt_phase_svea_c4", "%.4f") * ") | 1D χ2 FDTD |")
    say("  | FDTD/CMT SH peak compact-4 / Yee; Kerr SPM | " * g(N, "fdtd_cmt_sh_c4", "%.4f") * " / " * g(N, "fdtd_cmt_sh_yee", "%.4f") * "; " * g(N, "fdtd_kerr_ratio", "%.4f") * " | 1D FDTD |")
    say("  | dn_eff/dT, ΔT(arms) for 0.1 rad at 1 cm | " * g(H, "dneff_dT", "%.3g") * " /K, " * g(H, "dT_01rad_1cm", "%.3g") * " K | mode solver |")
    say("  | InGaAs PD on SiN: 90 % absorption length, spacer 0.05 / 0.2 um | " * g(V, "L90_s5", "%.1f") * " / " * g(V, "L90_s20", "%.1f") * " um | complex mode solver |")
    say("## Sections: modes eo rf mzi transition lateral fiber nonlinear thermal iiiv (results/skywater_tfln/<section>.txt)")
    close(io)
end

const SECTIONS = Dict("modes" => sec_modes, "eo" => sec_eo, "rf" => sec_rf, "mzi" => sec_mzi, "transition" => sec_transition, "lateral" => sec_lateral,
                      "fiber" => sec_fiber, "nonlinear" => sec_nonlinear, "thermal" => sec_thermal, "iiiv" => sec_iiiv, "summary" => sec_summary)
const ORDER = ["modes", "eo", "rf", "mzi", "transition", "lateral", "fiber", "nonlinear", "thermal", "iiiv", "summary"]
if SECTION == "all"
    for s in ORDER; @time SECTIONS[s](); end
else
    haskey(SECTIONS, SECTION) || error("unknown section $(SECTION); one of $(join(ORDER, " ")) all")
    @time SECTIONS[SECTION]()
end
