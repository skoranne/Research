# Superconducting-qubit designer (page 'sqc'): Josephson junction, transmon spectrum (charge basis, Mathieu, Koch
# asymptotics), flux-tunable SQUID transmon, λ/4 CPW readout with g, χ, κ, Purcell T1, pad capacitances (coplanar
# estimate; Palace electrostatic job `sqc_palace` for the Maxwell matrix), two-qubit coupling / ZZ, the full design chain
# and a transmon-modality estimate of an OpenQASM circuit (read-only use of the QC page's parser, qc_parse /
# qc_compile_basis from server/qc_qasm.jl).
# The physics lives in src/sqc.jl (module SQC, tested by test/t_sqc.jl); this file validates input and shapes output.
#
#   GET  /api/sqc/presets                                        substrates, junction defaults, coherence references
#   POST /api/sqc/junction  {Tc, T_K, mode: EJ|Ic|Rn, value, Jc_uA_um2, cs_fF_um2, d}
#   POST /api/sqc/transmon  {EJ_GHz, EC_GHz | C_fF, ng, N}
#   POST /api/sqc/tunable   {EJsum_GHz, d, EC_GHz, phi_bias, A_phi_uPhi0}
#   POST /api/sqc/readout   {EJ_GHz, EC_GHz, fr_GHz, w_um, s_um, substrate | eps_r, h_um, beta | g_MHz, kappa_MHz (0 = 2|χ|)}
#   POST /api/sqc/pads      {Lp_um, Wp_um, s_um, gp_um, wc_um, lc_um, sc_um, eps_r, CJ_fF, Cm_fF?, target_CS_fF?}
#   POST /api/sqc/coupling  {f1_GHz, f2_GHz, a1_MHz, a2_MHz, mode: direct|bus, Cc_fF, C1_fF, C2_fF, g1_MHz, g2_MHz, fr_GHz}
#   POST /api/sqc/design    {f01_GHz, ratio, Jc_uA_um2, fr_GHz, g_MHz, w_um, s_um, substrate, ...}  full chain (guide)
#   POST /api/sqc/qasm      {qasm | example, native: cz|iswap|cr, J_MHz, T1_us, T2_us, t1q_ns, ...}

include(joinpath(METAFD_ROOT, "src", "sqc.jl"))

"Run a physics call; argument errors of src/sqc.jl become 400s."
sqc_call(f) = try
    f()
catch e
    e isa ArgumentError ? throw(ApiError(400, e.msg)) : e isa DomainError ? throw(ApiError(400, sprint(showerror, e))) : rethrow()
end

# Substrates (cryogenic permittivity). Si: Krupka et al., IEEE Trans. MTT 54, 3995 (2006) (float-zone Si, ≈ 11.45 at cryogenic T).
# Sapphire (c-axis normal): ε⊥ = 9.3, ε∥ = 11.5 (Krupka et al., Meas. Sci. Technol. 10, 387 (1999)); for coplanar lines
# the equivalent isotropic permittivity is √(ε⊥ε∥) = 10.34 (with the thickness scaled by √(ε⊥/ε∥); conformal mapping of
# a uniaxial substrate, e.g. Simons 2001 §2.3).
const SQC_SUBSTRATES = Dict("Si" => 11.45, "sapphire" => sqrt(9.3 * 11.5))
const SQC_REFS = [
    "Koch et al., Phys. Rev. A 76, 042319 (2007): transmon Hamiltonian, Mathieu solution, charge dispersion, χ (eq. 3.8).",
    "Ambegaokar & Baratoff, Phys. Rev. Lett. 10, 486 (1963): Ic·Rn = (πΔ/2e) tanh(Δ/2kT).",
    "Simons, Coplanar Waveguide Circuits, Components, and Systems (Wiley 2001), ch. 2: CPW conformal mapping.",
    "Göppl et al., J. Appl. Phys. 104, 113904 (2008): CPW resonator lumped model.",
    "Houck et al., Phys. Rev. Lett. 101, 080502 (2008): Purcell decay of a transmon.",
    "Krantz et al., Appl. Phys. Rev. 6, 021318 (2019): design review (coupling, gates, readout).",
    "Place et al., Nat. Commun. 12, 1779 (2021) and Wang et al., npj Quantum Inf. 8, 3 (2022): T1 of 0.3–0.5 ms (Ta films).",
    "Abad et al., Phys. Rev. Lett. 129, 150504 (2022): coherence-limited gate fidelity 1 − F = d/(d+1)·Σ (t/2)(1/T1 + 1/Tφ)."]

function sqc_eps(b)
    sub = getstr(b, "substrate", "Si")
    sub == "custom" && return getnum(b, "eps_r", 11.45; lo = 1, hi = 100), sub
    haskey(SQC_SUBSTRATES, sub) || throw(ApiError(400, "substrate must be Si, sapphire or custom"))
    SQC_SUBSTRATES[sub], sub
end
sqc_h(b) = (h = getnum(b, "h_um", 0; lo = 0, hi = 1e5); h == 0 ? Inf : h * 1e-6)
sqc_ECin(b) = haskey(something(b, Dict()), "C_fF") && !haskey(b, "EC_GHz") ?
    SQC.ec_from_c(getnum(b, "C_fF", 75; lo = 0.1, hi = 1e5) * 1e-15) : getnum(b, "EC_GHz", 0.2585; lo = 1e-4, hi = 100)

route!("GET", "/api/sqc/presets", q -> Dict(
    "substrates" => SQC_SUBSTRATES, "references" => SQC_REFS,
    "aluminium" => Dict("Tc_K" => 1.2, "note" => "thin-film Al Tc ≈ 1.2 K (bulk 1.175 K); Δ0 = 1.764 kB Tc ≈ 182 µeV"),
    "coherence" => Dict("T1_us" => 100, "T2_us" => 100,
                        "note" => "Typical Al/AlOx transmons on Si or sapphire: T1, T2 ≈ 50–200 µs (Krantz 2019, Kjaergaard et al. Annu. Rev. CMP 11, 369 (2020)); best Ta-based devices 0.3–0.5 ms (Place 2021, Wang 2022).")))

# ---------------------------------------------------------------- junction
function sqc_junction(b)
    Tc = getnum(b, "Tc", 1.2; lo = 0.01, hi = 100)
    T = getnum(b, "T_K", 0.0; lo = 0, hi = 1000)
    mode = getstr(b, "mode", "EJ")
    v = getnum(b, "value", 13.44; lo = 1e-12, hi = 1e12)
    Jc = getnum(b, "Jc_uA_um2", 0.2; lo = 1e-6, hi = 1e4) * 1e6        # µA/µm² -> A/m²
    cs = getnum(b, "cs_fF_um2", 50; lo = 0, hi = 1e4) * 1e-3            # fF/µm² -> F/m²
    d = getnum(b, "d", 0.0; lo = -1, hi = 1)
    mode in ("EJ", "Ic", "Rn") || throw(ApiError(400, "mode must be EJ, Ic or Rn"))
    j = sqc_call(() -> mode == "EJ" ? SQC.junction(; Tc, T, EJ_GHz = v, Jc, cs) :
                      mode == "Ic" ? SQC.junction(; Tc, T, Ic = v * 1e-9, Jc, cs) : SQC.junction(; Tc, T, Rn = v, Jc, cs))
    Ts = collect(range(0, 0.999Tc, length = 60))
    Δ0 = SQC.bcs_gap(Tc)
    icrn = [SQC.ab_icrn(SQC.gap_T(Δ0, Tc, t); T = t) for t in Ts] ./ SQC.ab_icrn(Δ0)
    phis = collect(range(-1, 1, length = 201))
    warn = String[]
    T > 0.3Tc && push!(warn, "T = $(T) K > 0.3 Tc: the gap and Ic·Rn are reduced (AB with Δ(T)); qubits run at T ≪ Tc")
    j.area_um2 < 0.005 && push!(warn, "junction area $(round(j.area_um2; sigdigits = 3)) µm² is below ~0.005 µm²: hard to fabricate reproducibly; lower Jc")
    j.area_um2 > 4 && push!(warn, "junction area $(round(j.area_um2; sigdigits = 3)) µm² is large: its capacitance and TLS density grow; raise Jc")
    Dict("Tc" => Tc, "T_K" => T, "Delta0_ueV" => j.Δ0_ueV, "Delta_ueV" => j.Δ_ueV, "IcRn_uV" => j.IcRn_uV,
         "Ic_nA" => j.Ic * 1e9, "Rn_kOhm" => j.Rn / 1e3, "EJ_GHz" => j.EJ_GHz, "LJ_nH" => j.LJ * 1e9,
         "area_um2" => j.area_um2, "side_nm" => sqrt(j.area_um2) * 1e3, "Jc_uA_um2" => Jc / 1e6, "Jc_A_cm2" => Jc / 1e4,
         "CJ_fF" => j.CJ * 1e15,
         "ab_curve" => Dict("T_over_Tc" => Ts ./ Tc, "IcRn_norm" => icrn),
         "squid" => Dict("d" => d, "phi" => phis, "EJ_norm" => [SQC.squid_ej(1.0, d, p) for p in phis],
                         "EJ1_GHz" => j.EJ_GHz * (1 - d) / 2, "EJ2_GHz" => j.EJ_GHz * (1 + d) / 2),
         "warnings" => warn,
         "notes" => ["Ambegaokar–Baratoff Ic·Rn = (πΔ/2e) tanh(Δ/2kT) with the BCS gap Δ0 = 1.764 kB Tc and Δ(T) = Δ0 tanh(1.74 √(Tc/T − 1)).",
                     "Real Al/AlOx junctions often show Ic·Rn 10–20 % below AB; calibrate Jc and Rn on test junctions (room-temperature Rn scales ~10 % up at mK).",
                     "C_J = $(round(cs * 1e3; sigdigits = 3)) fF/µm² × area (assumed specific capacitance; typical Al/AlOx 45–75 fF/µm²)."])
end
route!("POST", "/api/sqc/junction", (q, b) -> sqc_junction(something(b, Dict())))

# ---------------------------------------------------------------- transmon
function sqc_transmon(b)
    EJ = getnum(b, "EJ_GHz", 13.44; lo = 0, hi = 1e4)
    EC = sqc_ECin(b)
    ng = getnum(b, "ng", 0.0; lo = -10, hi = 10)
    N = getint(b, "N", SQC.default_N(EJ, EC); lo = 2, hi = 200)
    r = EJ / EC
    r <= 2000 || throw(ApiError(400, "EJ/EC = $(round(r; sigdigits = 4)) > 2000: outside the designer's range"))
    out = sqc_call(() -> begin
        E = SQC.levels(EJ, EC; ng, N, nlev = 6)
        n = SQC.n_matrix(EJ, EC; ng, N, nlev = 4)
        sp = SQC.spectrum(EJ, EC; ng, N)
        disp = [SQC.charge_dispersion(EJ, EC, m; N) for m in 0:3]
        koch = r > 0 ? [SQC.koch_dispersion(EJ, EC, m) for m in 0:3] : fill(NaN, 4)
        # bands vs ng (lowest 4 levels, relative to E0(ng=0))
        ngs = collect(range(-1, 1, length = 81))
        E00 = SQC.levels(EJ, EC; ng = 0.0, N, nlev = 1)[1]
        bands = [SQC.levels(EJ, EC; ng = x, N, nlev = 4) .- E00 for x in ngs]
        # truncation convergence of E1 − E0 against a reference cutoff
        Nref = max(N, 60) + 20
        ref = SQC.levels(EJ, EC; ng, N = Nref, nlev = 4)
        conv = [(Nk = k, err = maximum(abs.(SQC.levels(EJ, EC; ng, N = k, nlev = 4) .- ref))) for k in 2:min(N + 5, 40)]
        # Mathieu: untruncated continued fraction, root polished from each matrix level
        mat = [SQC.mathieu_level(EJ, EC, ng, m; N) for m in 0:3]
        # dispersion vs EJ/EC (exact vs Koch asymptotic), normalised by EC
        # (exact ε_m below ~1e-12·EJ is under the double-precision resolution of E_m: not plotted)
        rs = exp.(range(log(1), log(max(200, 2r)), length = 60))
        res_ok(x, v) = abs(v) > 1e-12 * (x + 1) ? abs(v) : NaN
        dsw = [(res_ok(x, SQC.charge_dispersion(x * EC, EC, 0) / EC), res_ok(x, SQC.charge_dispersion(x * EC, EC, 1) / EC),
                abs(SQC.koch_dispersion(x * EC, EC, 0)) / EC, abs(SQC.koch_dispersion(x * EC, EC, 1)) / EC,
                SQC.spectrum(x * EC, EC).alpha / EC) for x in rs]
        f01_disp = disp[2] - disp[1]
        # independent phase-grid solver (finite differences, twisted boundary condition): wavefunctions and a check
        ph = SQC.phase_solve(EJ, EC, ng; M = 128, nlev = 4)
        ph2 = SQC.phase_solve(EJ, EC, ng; M = 256, nlev = 4)
        rich = (16 .* ph2.E .- ph.E) ./ 15
        ψs = [abs2.(ph2.ψ[:, m]) ./ (2π / 256) for m in 1:4]
        warn = String[]
        r < 20 && push!(warn, "EJ/EC = $(round(r; sigdigits = 3)) < 20: charge-sensitive (Cooper-pair-box side of the crossover); dephasing from 1/f charge noise")
        abs(f01_disp) * 1e6 > 10 && push!(warn, "f01 charge dispersion $(round(abs(f01_disp) * 1e6; sigdigits = 3)) kHz > 10 kHz")
        maximum(c.err for c in conv if c.Nk == N) > 1e-9 && push!(warn, "charge cutoff N = $(N) is not converged to 1e-9 GHz: raise N")
        Dict("EJ_GHz" => EJ, "EC_GHz" => EC, "ratio" => r, "ng" => ng, "N" => N, "C_sigma_fF" => SQC.c_from_ec(EC) * 1e15,
             "levels_GHz" => E, "f01_GHz" => sp.f01, "f12_GHz" => sp.f12, "alpha_MHz" => 1e3 * sp.alpha,
             "f01_asym_GHz" => sqrt(8EJ * EC) - EC, "alpha_asym_MHz" => -1e3 * EC,
             "koch_levels_GHz" => [SQC.koch_level(EJ, EC, m) for m in 0:3],
             "n01" => abs(n[1, 2]), "n12" => abs(n[2, 3]), "n02" => abs(n[1, 3]),
             "n01_asym" => (EJ / (8EC))^0.25 / sqrt(2),
             "dispersion_kHz" => 1e6 .* disp, "koch_dispersion_kHz" => 1e6 .* koch, "f01_dispersion_kHz" => 1e6 * f01_disp,
             "bands" => Dict("ng" => ngs, "E" => [[bnd[m] for bnd in bands] for m in 1:4]),
             "convergence" => [Dict("N" => c.Nk, "err_GHz" => c.err) for c in conv],
             "phase" => Dict("phi" => ph2.φ, "V_GHz" => ph2.V, "prob" => ψs, "levels_GHz" => rich,
                             "max_diff_GHz" => maximum(abs.(rich .- E[1:4])), "cos_expect" => SQC.phase_cos_expect(ph2, 0)),
             "mathieu" => Dict("levels_GHz" => mat, "max_diff_GHz" => maximum(abs.(mat .- E[1:4])),
                               "q" => -EJ / (2EC), "nu" => -2ng),
             "sweep" => Dict("ratio" => rs, "eps0" => getindex.(dsw, 1), "eps1" => getindex.(dsw, 2),
                             "koch0" => getindex.(dsw, 3), "koch1" => getindex.(dsw, 4), "alpha_over_EC" => getindex.(dsw, 5)),
             "warnings" => warn)
    end)
    out
end
route!("POST", "/api/sqc/transmon", (q, b) -> sqc_transmon(something(b, Dict())))

# ---------------------------------------------------------------- flux-tunable (SQUID) transmon
function sqc_tunable(b)
    EJs = getnum(b, "EJsum_GHz", 20.0; lo = 1e-3, hi = 1e4)
    d = getnum(b, "d", 0.0; lo = -1, hi = 1)
    EC = getnum(b, "EC_GHz", 0.2585; lo = 1e-4, hi = 100)
    pb = getnum(b, "phi_bias", 0.0; lo = -1, hi = 1)
    AΦ = getnum(b, "A_phi_uPhi0", 2.0; lo = 0, hi = 1000) * 1e-6
    sqc_call(() -> begin
        phis = collect(range(-1, 1, length = 161))
        f = SQC.tunable_f01(EJs, d, EC, phis)
        fd = SQC.flux_dephasing(EJs, d, EC, pb; AΦ = max(AΦ, 1e-30))
        fmax = SQC.tunable_f01(EJs, d, EC, [0.0])[1]
        fmin = abs(d) > 0 ? SQC.tunable_f01(EJs, d, EC, [0.5])[1] : NaN
        Dict("phi" => phis, "f01_GHz" => f, "f_max_GHz" => fmax, "f_min_GHz" => fmin,
             "EJ_bias_GHz" => SQC.squid_ej(EJs, d, pb), "f01_bias_GHz" => SQC.tunable_f01(EJs, d, EC, [pb])[1],
             "dfdphi_GHz_per_Phi0" => fd.dfdphi_GHz, "Tphi_flux_us" => AΦ > 0 ? fd.Tphi * 1e6 : Inf,
             "notes" => ["EJ(Φ) = EJΣ √(cos²(πΦ/Φ0) + d² sin²(πΦ/Φ0)) (Koch eq. 2.18, loop inductance neglected).",
                         "Tφ from 1/f flux noise of amplitude A_Φ (Φ0/√Hz at 1 Hz) at the bias point; zero at the sweet spots Φ = 0, Φ0/2 to first order (second-order terms not included)."])
    end)
end
route!("POST", "/api/sqc/tunable", (q, b) -> sqc_tunable(something(b, Dict())))

# ---------------------------------------------------------------- readout resonator, g, χ, Purcell
function sqc_readout_calc(EJ, EC, fr, w, s, εr, h, gspec, κin)
    E = SQC.levels(EJ, EC; nlev = 6); n = SQC.n_matrix(EJ, EC; nlev = 6)
    sp = SQC.spectrum(EJ, EC)
    ℓ = SQC.quarter_wave_length(fr * 1e9, w, s, εr; h)
    res = SQC.quarter_wave(ℓ, w, s, εr; h)
    V0 = SQC.vrms0(res.f0, res.Cr)
    CΣ = SQC.c_from_ec(EC)
    # g from β, or β from a target g
    β, g = if gspec.kind == :beta
        gspec.v, SQC.coupling_g(gspec.v, res.f0, res.Cr, n[1, 2]) / 1e9
    else
        b1 = gspec.v * 1e9 / SQC.coupling_g(1.0, res.f0, res.Cr, n[1, 2])
        b1, gspec.v
    end
    kc = SQC.koch_chi(E, n, fr, g)
    ex = SQC.jc_chi_exact(E, n, fr, g)
    Δ = sp.f01 - fr
    χa = SQC.chi_approx(g, Δ, EC)
    κ = κin > 0 ? κin : 2abs(kc.chi)                                    # GHz
    T1p = SQC.purcell_t1(g * 1e9, Δ * 1e9, κ * 1e9)
    ncrit = (Δ / (2g))^2
    warn = String[]
    abs(g / Δ) > 0.1 && push!(warn, "g/Δ = $(round(g / Δ; sigdigits = 3)): not deep in the dispersive regime (n_crit = $(round(ncrit; sigdigits = 3)))")
    abs(Δ) < abs(sp.alpha) && push!(warn, "|Δ| < |α|: straddling regime, χ changes sign around here; Koch eq. 3.8 still applies but check the exact value")
    T1p < 1e-3 && push!(warn, "Purcell T1 = $(round(T1p * 1e6; sigdigits = 3)) µs < 1 ms: limits coherence; add a Purcell filter or increase Δ/g")
    Dict("EJ_GHz" => EJ, "EC_GHz" => EC, "f01_GHz" => sp.f01, "alpha_MHz" => 1e3sp.alpha,
         "fr_GHz" => fr, "length_mm" => ℓ * 1e3, "eeff" => res.eeff, "Z0_Ohm" => res.Z0, "Cr_fF" => res.Cr * 1e15,
         "Lr_nH" => res.Lr * 1e9, "Vrms0_uV" => V0 * 1e6, "eps_r" => εr,
         "beta" => β, "Cg_fF" => β * CΣ * 1e15, "C_sigma_fF" => CΣ * 1e15, "n01" => abs(n[1, 2]),
         "g_MHz" => 1e3g, "g12_MHz" => 1e3kc.g12, "Delta_GHz" => Δ,
         "chi_MHz" => 1e3kc.chi, "chi01_MHz" => 1e3kc.chi01, "chi12_MHz" => 1e3kc.chi12, "chi_exact_MHz" => 1e3ex.chi,
         "chi_approx_MHz" => 1e3χa, "chi_2level_MHz" => 1e3 * g^2 / Δ, "fr_dressed_GHz" => kc.fr_shifted,
         "kappa_MHz" => 1e3κ, "kappa_auto" => κin <= 0, "Qext" => fr / κ, "T1_purcell_us" => T1p * 1e6, "n_crit" => ncrit,
         "warnings" => warn,
         "notes" => ["CPW by conformal mapping (zero-thickness metal, infinite grounds, substrate thickness h; Simons 2001); no kinetic inductance (adds a few % for thin Al: f drops).",
                     "λ/4 resonator: f0 = c/(4ℓ√ε_eff); near f0 it is a parallel LC with Cr = C′ℓ/2, Lr = 8L′ℓ/π²; V⁰rms = √(ħωr/2Cr) at the open (coupling) end.",
                     "g_ij = 2βeV⁰rms⟨i|n|j⟩/h; χ = χ01 − χ12/2 (Koch eq. 3.8); χ_exact: diagonalisation of 6 transmon levels × 7 photons (RWA).",
                     κin <= 0 ? "κ chosen as 2|χ| (maximum measurement SNR for a given photon number; Gambetta et al. PRA 77, 012112 (2008))." : "κ as given.",
                     "Purcell T1 = (Δ/g)²/κ (single mode, no Purcell filter)."])
end
function sqc_readout(b)
    EJ = getnum(b, "EJ_GHz", 13.44; lo = 1e-3, hi = 1e4); EC = sqc_ECin(b)
    fr = getnum(b, "fr_GHz", 7.0; lo = 0.1, hi = 100)
    w = getnum(b, "w_um", 10; lo = 0.1, hi = 1e4) * 1e-6; s = getnum(b, "s_um", 6; lo = 0.1, hi = 1e4) * 1e-6
    εr, _ = sqc_eps(b); h = sqc_h(b)
    gspec = haskey(something(b, Dict()), "beta") ? (kind = :beta, v = getnum(b, "beta", 0.05; lo = 1e-6, hi = 1)) :
                                                   (kind = :g, v = getnum(b, "g_MHz", 60; lo = 1e-3, hi = 5000) / 1e3)
    κ = getnum(b, "kappa_MHz", 0; lo = 0, hi = 1e4) / 1e3
    sqc_call(() -> sqc_readout_calc(EJ, EC, fr, w, s, εr, h, gspec, κ))
end
route!("POST", "/api/sqc/readout", (q, b) -> sqc_readout(something(b, Dict())))

# ---------------------------------------------------------------- pad capacitances
function sqc_pads(b)
    u = 1e-6
    L(k, d) = getnum(b, k, d; lo = 0, hi = 1e5) * u
    Lp = L("Lp_um", 100); Wp = L("Wp_um", 456); s = L("s_um", 30); gp = L("gp_um", 30)
    wc = L("wc_um", 30); lc = L("lc_um", 87); sc = L("sc_um", 30)
    εr, sub = sqc_eps(b)
    CJ = getnum(b, "CJ_fF", 6.7; lo = 0, hi = 1e4) * 1e-15
    tgt = getnum(b, "target_CS_fF", 0; lo = 0, hi = 1e5)
    out = sqc_call(() -> begin
        est = SQC.pad_capacitance(; Lp, Wp, s, gp, wc, lc, sc, εr)
        ft = SQC.floating_transmon(est.Cm; CJ)
        d = Dict{String,Any}("analytic" => Dict("Cm_fF" => est.Cm .* 1e15, "parts_fF" => Dict(string(k) => v * 1e15 for (k, v) in pairs(est.parts)),
                                                "C_sigma_fF" => ft.CΣ * 1e15, "beta" => ft.beta, "EC_GHz" => SQC.ec_from_c(ft.CΣ)),
                             "eps_r" => εr, "substrate" => sub, "CJ_fF" => CJ * 1e15,
                             "notes" => ["Analytic: edges as independent 2D coplanar lines (pad–pad: coplanar strips; pad–ground: half a CPW), no ground screening of the pad–pad field, no corners. It over-estimates C12 (measured against Palace: see the guide). Use the Palace job for the design value.",
                                         "CΣ = CJ + C12 + CaCb/(Ca + Cb) with the coupler AC-grounded; β = (V1 − V2)/V_coupler (floating pads)."])
        if tgt > 0
            # width Wp that gives the target CΣ with the analytic model (CΣ grows monotonically with Wp)
            f(W) = SQC.floating_transmon(SQC.pad_capacitance(; Lp, Wp = W, s, gp, wc, lc = min(lc, W), sc, εr).Cm; CJ).CΣ * 1e15 - tgt
            lo, hi = 1e-6, 1e-2
            f(lo) < 0 < f(hi) || throw(ApiError(400, "no pad width in 1 µm … 10 mm gives CΣ = $(tgt) fF with these pads"))
            for _ in 1:80; m = sqrt(lo * hi); f(m) < 0 ? (lo = m) : (hi = m); end
            d["Wp_for_target_um"] = sqrt(lo * hi) * 1e6
        end
        Cm = get(b === nothing ? Dict() : b, "Cm_fF", nothing)
        if Cm !== nothing
            (Cm isa AbstractVector && length(Cm) in (2, 3) && all(r -> r isa AbstractVector && length(r) == length(Cm) && all(x -> x isa Number, r), Cm)) ||
                throw(ApiError(400, "Cm_fF must be a 2×2 or 3×3 matrix of numbers (fF)"))
            M = [Float64(Cm[i][j]) for i in eachindex(Cm), j in eachindex(Cm)] .* 1e-15
            fp = SQC.floating_transmon(M; CJ)
            d["palace"] = Dict("Cm_fF" => M .* 1e15, "C_sigma_fF" => fp.CΣ * 1e15, "beta" => fp.beta, "EC_GHz" => SQC.ec_from_c(fp.CΣ),
                               "C12_fF" => fp.C12 * 1e15 - CJ * 1e15, "Ca_fF" => fp.Ca * 1e15, "Cb_fF" => fp.Cb * 1e15)
            d["ratio_analytic_over_palace"] = ft.CΣ / fp.CΣ
        end
        d
    end)
    out
end
route!("POST", "/api/sqc/pads", (q, b) -> sqc_pads(something(b, Dict())))

# ---------------------------------------------------------------- two qubits
function sqc_coupling(b)
    f1 = getnum(b, "f1_GHz", 5.0; lo = 0.01, hi = 100); f2 = getnum(b, "f2_GHz", 5.2; lo = 0.01, hi = 100)
    a1 = getnum(b, "a1_MHz", -296; lo = -5000, hi = 0) / 1e3; a2 = getnum(b, "a2_MHz", -296; lo = -5000, hi = 0) / 1e3
    mode = getstr(b, "mode", "direct")
    mode in ("direct", "bus") || throw(ApiError(400, "mode must be direct or bus"))
    Ω = getnum(b, "Omega_MHz", 50; lo = 0.001, hi = 1e4) * 1e6
    sqc_call(() -> begin
        J, extra = if mode == "direct"
            Cc = getnum(b, "Cc_fF", 1.0; lo = 0, hi = 1e4) * 1e-15
            C1 = getnum(b, "C1_fF", 75; lo = 0.1, hi = 1e5) * 1e-15; C2 = getnum(b, "C2_fF", 75; lo = 0.1, hi = 1e5) * 1e-15
            Jh = SQC.cap_J(Cc, C1, C2, f1, f2)
            # matrix-element version: transmon n01 at the EC of each island (EJ from f, EC)
            n1 = (EC1 = SQC.ec_from_c(C1); abs(SQC.n_matrix(SQC.ej_for_f01(f1, EC1), EC1; nlev = 2)[1, 2]))
            n2 = (EC2 = SQC.ec_from_c(C2); abs(SQC.n_matrix(SQC.ej_for_f01(f2, EC2), EC2; nlev = 2)[1, 2]))
            Jn = SQC.cap_J_n(Cc, C1, C2, n1, n2) / 1e9
            Jh, Dict("J_harmonic_MHz" => 1e3Jh, "J_matrix_element_MHz" => 1e3Jn, "Cc_fF" => Cc * 1e15)
        else
            g1 = getnum(b, "g1_MHz", 60; lo = 0, hi = 5000) / 1e3; g2 = getnum(b, "g2_MHz", 60; lo = 0, hi = 5000) / 1e3
            fr = getnum(b, "fr_GHz", 7.0; lo = 0.01, hi = 100)
            (fr == f1 || fr == f2) && throw(ApiError(400, "bus resonator degenerate with a qubit"))
            SQC.bus_J(g1, g2, f1 - fr, f2 - fr), Dict("fr_GHz" => fr)
        end
        Δ = f1 - f2
        ζ = SQC.zz_static(J, Δ, a1, a2)
        ζx = SQC.zz_exact(f1, a1, f2, a2, J)
        tcz = J != 0 ? SQC.gate_time_2q("cz", J * 1e9) : Inf
        tis = J != 0 ? SQC.gate_time_2q("iswap", J * 1e9) : Inf
        tcr = J != 0 && Δ != 0 && Δ != -a1 ? SQC.gate_time_2q("cr", J * 1e9; Ω, Δ = Δ * 1e9, α = a1 * 1e9) : Inf
        warn = String[]
        abs(J) > 0.1abs(Δ) && Δ != 0 && push!(warn, "|J| > 0.1|Δ|: perturbative ZZ formula unreliable (use the exact value)")
        abs(Δ + a1) < 5abs(J) || abs(Δ - a2) < 5abs(J) ? push!(warn, "near the |11⟩–|20⟩ / |02⟩ resonance: ZZ is large and the formula diverges") : nothing
        merge(extra, Dict("mode" => mode, "J_MHz" => 1e3J, "Delta_GHz" => Δ, "zz_kHz" => 1e6ζ, "zz_exact_kHz" => 1e6ζx,
             "t_cz_ns" => tcz * 1e9, "t_iswap_ns" => tis * 1e9, "t_cr_ns" => tcr * 1e9, "warnings" => warn,
             "notes" => ["Exchange coupling of the 0–1 transitions; ZZ ζ = E11 − E10 − E01 + E00 from second-order perturbation theory and from exact diagonalisation of two 5-level Duffing transmons (RWA).",
                         "CZ: π/(√2 J) at the |11⟩–|02⟩ resonance (flux-tuned); iSWAP: π/(2J) on resonance; CR: π/(2Ω_ZX), Ω_ZX = JΩα/(Δ(Δ+α)) (leading order). Gate times exclude ramps and echoes."]))
    end)
end
route!("POST", "/api/sqc/coupling", (q, b) -> sqc_coupling(something(b, Dict())))

# ---------------------------------------------------------------- full design chain (the guide's design)
function sqc_design(b)
    f01 = getnum(b, "f01_GHz", 5.0; lo = 0.1, hi = 50)
    r = getnum(b, "ratio", 52; lo = 1, hi = 1000)
    Jc = getnum(b, "Jc_uA_um2", 0.2; lo = 1e-6, hi = 1e4)
    Tc = getnum(b, "Tc", 1.2; lo = 0.01, hi = 100)
    cs = getnum(b, "cs_fF_um2", 50; lo = 0, hi = 1e4)
    fr = getnum(b, "fr_GHz", 7.0; lo = 0.1, hi = 100)
    g = getnum(b, "g_MHz", 60; lo = 0.001, hi = 5000)
    w = getnum(b, "w_um", 10; lo = 0.1, hi = 1e4); s = getnum(b, "s_um", 6; lo = 0.1, hi = 1e4)
    κ = getnum(b, "kappa_MHz", 0; lo = 0, hi = 1e4)
    T1 = getnum(b, "T1_us", 100; lo = 0.001, hi = 1e6); T2 = getnum(b, "T2_us", 100; lo = 0.001, hi = 2e6)
    d = getnum(b, "squid_d", 0.2; lo = 0, hi = 1)
    ftop = getnum(b, "f_max_GHz", 5.5; lo = 0.1, hi = 50)
    sqc_call(() -> begin
        x = SQC.design_from_f01(f01, r)
        tr = sqc_transmon(Dict("EJ_GHz" => x.EJ, "EC_GHz" => x.EC))
        jn = sqc_junction(Dict("Tc" => Tc, "mode" => "EJ", "value" => x.EJ, "Jc_uA_um2" => Jc, "cs_fF_um2" => cs))
        ro = sqc_readout(merge(Dict{String,Any}(k => v for (k, v) in something(b, Dict()) if k in ("substrate", "eps_r", "h_um")),
                               Dict("EJ_GHz" => x.EJ, "EC_GHz" => x.EC, "fr_GHz" => fr, "g_MHz" => g, "w_um" => w, "s_um" => s, "kappa_MHz" => κ)))
        # tunable variant: same EC, SQUID with EJΣ such that f01(Φ=0) = f_max, asymmetry d (two sweet spots)
        EJs = SQC.ej_for_f01(ftop, x.EC)
        tu = sqc_tunable(Dict("EJsum_GHz" => EJs, "d" => d, "EC_GHz" => x.EC, "phi_bias" => 0.25))
        tφ = SQC.tphi(T1 * 1e-6, T2 * 1e-6)
        Dict("spec" => Dict("f01_GHz" => f01, "ratio" => r, "fr_GHz" => fr, "g_MHz" => g),
             "qubit" => Dict("EJ_GHz" => x.EJ, "EC_GHz" => x.EC, "ratio" => x.EJ / x.EC, "C_sigma_fF" => tr["C_sigma_fF"],
                             "f01_GHz" => tr["f01_GHz"], "alpha_MHz" => tr["alpha_MHz"], "f01_dispersion_kHz" => tr["f01_dispersion_kHz"],
                             "n01" => tr["n01"]),
             "junction" => Dict(k => jn[k] for k in ("Ic_nA", "Rn_kOhm", "LJ_nH", "area_um2", "side_nm", "Jc_uA_um2", "Jc_A_cm2", "CJ_fF", "IcRn_uV", "Delta0_ueV")),
             "readout" => Dict(k => ro[k] for k in ("fr_GHz", "length_mm", "eeff", "Z0_Ohm", "Cr_fF", "Vrms0_uV", "beta", "Cg_fF", "g_MHz",
                                                    "Delta_GHz", "chi_MHz", "chi_exact_MHz", "kappa_MHz", "Qext", "T1_purcell_us", "n_crit")),
             "pads_target" => Dict("C_sigma_fF" => tr["C_sigma_fF"], "C_geom_fF" => tr["C_sigma_fF"] - jn["CJ_fF"], "Cg_fF" => ro["Cg_fF"]),
             "tunable" => Dict("EJsum_GHz" => EJs, "d" => d, "EJ1_GHz" => EJs * (1 - d) / 2, "EJ2_GHz" => EJs * (1 + d) / 2,
                               "f_max_GHz" => tu["f_max_GHz"], "f_min_GHz" => tu["f_min_GHz"],
                               "dfdphi_quarter_GHz" => tu["dfdphi_GHz_per_Phi0"], "Tphi_quarter_us" => tu["Tphi_flux_us"],
                               "area1_um2" => SQC.ic_from_ej(SQC.GHz_to_J(EJs * (1 - d) / 2)) / (Jc * 1e6) * 1e12,
                               "area2_um2" => SQC.ic_from_ej(SQC.GHz_to_J(EJs * (1 + d) / 2)) / (Jc * 1e6) * 1e12),
             "coherence" => Dict("T1_us" => T1, "T2_us" => T2, "Tphi_us" => tφ * 1e6,
                                 "T1_total_us" => 1 / (1 / T1 + 1 / ro["T1_purcell_us"])),
             "warnings" => vcat(tr["warnings"], jn["warnings"], ro["warnings"]))
    end)
end
route!("POST", "/api/sqc/design", (q, b) -> sqc_design(something(b, Dict())))

# ---------------------------------------------------------------- QASM -> transmon modality estimate
# Decomposition of the basis gates of qc_compile_basis into transmon natives: (#2q native gates, #1q physical pulses on
# each listed qubit). Virtual-Z gates (z, s, sdg, t, tdg, rz) take no time (frame changes, McKay et al. PRA 96, 022330 (2017)).
const SQC_DECOMP = Dict(
    "cz" => Dict("cz" => (1, 0), "iswap" => (2, 4), "cr" => (1, 4)),        # CR: CZ = H·CNOT·H, echoed CR has 2 π pulses on the control
    "cx" => Dict("cz" => (1, 2), "iswap" => (2, 5), "cr" => (1, 3)))
const SQC_VIRTUAL = ("z", "s", "sdg", "t", "tdg", "rz")
function sqc_qasm(b)
    b === nothing && throw(ApiError(400, "body missing"))
    src = getstr(b, "qasm", "")
    if isempty(src)
        ex = getstr(b, "example", "")
        occursin(r"^[\w-]+$", ex) || throw(ApiError(400, "give qasm text or an example name"))
        p = joinpath(GUI_ROOT, "static", "qasm", ex * ".qasm")
        isfile(p) || throw(ApiError(404, "no example $(ex)"))
        src = read(p, String)
    end
    native = getstr(b, "native", "cz")
    native in ("cz", "iswap", "cr") || throw(ApiError(400, "native must be cz, iswap or cr"))
    J = getnum(b, "J_MHz", 10; lo = 0.01, hi = 1000) * 1e6
    T1 = getnum(b, "T1_us", 100; lo = 0.01, hi = 1e6) * 1e-6
    T2 = getnum(b, "T2_us", 100; lo = 0.01, hi = 2e6) * 1e-6
    t1 = getnum(b, "t1q_ns", 25; lo = 1, hi = 1e5) * 1e-9
    Ω = getnum(b, "Omega_MHz", 50; lo = 0.01, hi = 1e4) * 1e6
    Δ = getnum(b, "Delta_MHz", 200; lo = -1e5, hi = 1e5) * 1e6
    α = getnum(b, "alpha_MHz", -296; lo = -5000, hi = 0) * 1e6
    tro = getnum(b, "t_ro_ns", 500; lo = 0, hi = 1e6) * 1e-9
    ero = getnum(b, "readout_error", 0.01; lo = 0, hi = 0.5)
    T2 <= 2T1 || throw(ApiError(400, "T2 must not exceed 2·T1"))
    c = qc_parse(src)
    lc = qc_compile_basis(c)
    t2 = sqc_call(() -> SQC.gate_time_2q(native, J; Ω, Δ, α))
    busy = zeros(c.n); ready = zeros(c.n)
    err = 0.0; n2 = 0; n1 = 0; nv = 0
    used = falses(c.n)
    for g in lc.gates
        qs = g.qubits .+ 1
        used[qs] .= true
        if g.name in SQC_VIRTUAL
            nv += 1; continue
        end
        if length(qs) == 1
            dur = t1; n1 += 1
            err += SQC.coherence_error(dur, 1, T1, T2)
        else
            k2, k1 = SQC_DECOMP[g.name][native]
            dur = k2 * t2 + k1 * t1
            n2 += k2; n1 += k1
            err += SQC.coherence_error(dur, 2, T1, T2)
        end
        t0 = maximum(ready[qs]); ready[qs] .= t0 + dur; busy[qs] .+= dur
    end
    total = maximum(ready; init = 0.0)
    idle = [used[q] ? total - busy[q] : 0.0 for q in 1:c.n]
    err_idle = sum(SQC.coherence_error(t, 1, T1, T2) for t in idle; init = 0.0)
    nm = length(c.measures)
    F_gates = exp(-err); F_idle = exp(-err_idle); F_ro = (1 - ero)^nm
    warn = String[]
    t1 * abs(α) < 2.5 && push!(warn, "t_1q × |α| = $(round(t1 * abs(α); sigdigits = 3)) < 2.5: leakage to |2⟩ without DRAG shaping")
    native == "cr" && abs(Δ) > abs(α) && push!(warn, "CR detuning |Δ| > |α|: outside the usual straddling regime, Ω_ZX is small")
    c.n > 1 && n2 == 0 && push!(warn, "no two-qubit gates")
    Dict("n_qubits" => c.n, "native" => native, "J_MHz" => J / 1e6, "t2q_ns" => t2 * 1e9, "t1q_ns" => t1 * 1e9,
         "counts" => Dict("native_2q" => n2, "pulses_1q" => n1, "virtual_z" => nv, "basis_gates" => length(lc.gates),
                          "source_gates" => length(c.gates), "measurements" => nm),
         "duration_ns" => total * 1e9, "duration_with_readout_ns" => (total + (nm > 0 ? tro : 0.0)) * 1e9,
         "error_gates" => err, "error_idle" => err_idle,
         "fidelity_gates" => F_gates, "fidelity_idle" => F_idle, "fidelity_readout" => F_ro, "fidelity" => F_gates * F_idle * F_ro,
         "T1_us" => T1 * 1e6, "T2_us" => T2 * 1e6, "Tphi_us" => SQC.tphi(T1, T2) * 1e6,
         "per_gate_error" => Dict("1q" => SQC.coherence_error(t1, 1, T1, T2),
                                  "native_2q" => SQC.coherence_error(t2, 2, T1, T2)),
         "warnings" => vcat(c.warnings, warn),
         "notes" => ["Circuit parsed and lowered by the Quantum computer page (qc_parse, qc_compile_basis; read-only).",
                     "Transmon natives: virtual Z (zero time), one physical π or π/2 pulse per h / x (t_1q), and $(native) for two-qubit gates (cz → $(SQC_DECOMP["cz"][native]), cx → $(SQC_DECOMP["cx"][native]) as (native 2q, 1q pulses)).",
                     "Coherence-limited only: 1 − F = d/(d+1)·Σ(t/2)(1/T1 + 1/Tφ) per gate, idle qubits decohere for the rest of the circuit (ASAP schedule, all-to-all connectivity assumed: no SWAP routing). No control errors, leakage, crosstalk or ZZ; readout as a fixed error per measured qubit."])
end
route!("POST", "/api/sqc/qasm", (q, b) -> sqc_qasm(b))

# precompile the page's first requests in the background after start
warmup!(() -> (sqc_design(Dict()); sqc_pads(Dict()); sqc_coupling(Dict()); sqc_qasm(Dict("example" => "bell")); nothing))
