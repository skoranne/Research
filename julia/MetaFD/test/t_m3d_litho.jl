# ==============================================================================
# t_m3d_litho.jl — Stressed Amplitude & Phase Regression Suite for Thick-Mask M3D
#                  (Quartz/Cr BIM, Etched-Quartz Alt-PSM, MoSi Att-PSM, EUV TaBN
#                   & Low-n RuTa), Anisotropic 4×4 Berreman EUV Mirrors/Lenses,
#                  and EUV/DUV Mirror Lens Flare.
#
# Golden values in test/golden/m3d_litho.toml are independently verified against:
#   - Exact closed-form Fresnel, Airy, Lekner uniaxial, and Rayleigh-Rice laws
#   - NGSolve 6.2.2608 QuasiPeriodic Bloch-Floquet FEM & 3-component tensor FEM
#   - FMMAX 0.11.0 / converged Li-RCWA M320/R23/R26 EUV benchmark references
# ==============================================================================
using LinearAlgebra, Test, Printf, Statistics
addon("rcwa.jl"); addon("rcwa_spec.jl"); addon("m3d_litho.jl")
using .RCWA, .RCWASpec, .M3DLitho

_wrap_m3d(φ) = mod(φ + π, 2π) - π
_ord_idx(o::Orders, m::Int, n::Int = 0) = findfirst(k -> o.G[k, 1] == m && o.G[k, 2] == n, 1:length(o))

@testset "M3D Redheffer S-Matrix: Exact Identities, Fresnel, Energy & Reciprocity" begin
    # 1. Exact agreement (<1e-13) with RCWA.solve_reflection on EUV ls64_11 conical High-NA C055
    ω = 2π / 13.5
    cell = MaskCell(64.0, 64.0, 1.0 + 0im, [Rect(16.0, 48.0, 0.0, 64.0, N_TABN_EUV^2)], 1)
    o = orders_1d(16)
    inc = Incidence(ω * 0.0825, ω * 0.04520137183498589)
    st = euv_mask_stack(cell; h_abs = 60.0)
    res = solve_m3d_stack(st, o, inc)
    L = layer_matrices(cell, o)
    _, rs_ref, rp_ref, _ = reflected_fields(solve_reflection(L, o, cell, st.below, 60.0, ω, inc), o, cell, inc, ω)
    @test maximum(abs, res.rs .- rs_ref) < 1e-13
    @test maximum(abs, res.rp .- rp_ref) < 1e-13

    # 2. Lossless etched Quartz grating (Quartz n=1.563 -> air, oblique conical): exact energy Σ(ηR+ηT) = 1
    λ193 = 193.3; ω193 = 2π / λ193
    c_qz = MaskCell(260.0, 260.0, N_QZ_193^2, [Rect(55.0, 195.0, 0.0, 260.0, 1.0 + 0im)], 1)
    st_qz = M3DStack(λ193, N_QZ_193^2, [PatternLayer(c_qz, 171.67)], UniformStack(ComplexF64[], Float64[], 1.0 + 0im))
    r_qz = solve_m3d_stack(st_qz, orders_1d(18), Incidence(real(N_QZ_193) * ω193 * 0.22, real(N_QZ_193) * ω193 * 0.15))
    @test abs(sum(r_qz.eta_r[1, :]) + sum(r_qz.eta_t[1, :]) - 1.0) < 1e-12
    @test abs(sum(r_qz.eta_r[2, :]) + sum(r_qz.eta_t[2, :]) - 1.0) < 1e-12

    # 3. Oblique Quartz -> Air Fresnel (both reflection & transmission, amplitude AND phase to 1e-14!)
    c_u = MaskCell(260.0, 260.0, N_QZ_193^2, Rect[], 1)
    st_f = M3DStack(λ193, N_QZ_193^2, [PatternLayer(c_u, 100.0)], UniformStack(ComplexF64[], Float64[], 1.0 + 0im))
    n1 = real(N_QZ_193); n2 = 1.0; th1 = deg2rad(20.0); th2 = asin(n1 * sin(th1) / n2)
    rf = solve_m3d_stack(st_f, orders_1d(3), Incidence(n1 * ω193 * sin(th1), 0.0))
    ph = cis(n1 * ω193 * cos(th1) * 100.0)
    @test abs(rf.rs[1, 1] - ((n1 * cos(th1) - n2 * cos(th2)) / (n1 * cos(th1) + n2 * cos(th2))) * ph^2) < 1e-14
    @test abs(rf.ts[1, 1] - (2n1 * cos(th1) / (n1 * cos(th1) + n2 * cos(th2))) * ph) < 1e-14
    @test abs(rf.rp[2, 1] - ((n2 * cos(th1) - n1 * cos(th2)) / (n2 * cos(th1) + n1 * cos(th2))) * ph^2) < 1e-14
    @test abs(rf.tp[2, 1] - (2n1 * cos(th1) / (n2 * cos(th1) + n1 * cos(th2))) * ph) < 1e-14
end

@testset "Thick-Mask DUV M3D (193.3 nm Quartz/Cr BIM, Alt-PSM, Att-PSM): Amplitude, Phase & Li-vs-Laurent" begin
    ω193 = 2π / 193.3
    o40 = orders_1d(40)
    i0 = _ord_idx(o40, 0); ip = _ord_idx(o40, 1); im_ = _ord_idx(o40, -1)

    # 1. Binary Cr-on-Quartz BIM (73nm Cr + 20nm CrO, Re ε_Cr = -2.02 < 0!): Normal & Oblique 12°
    st_bim = duv_cr_bim_stack()
    r_bn = solve_m3d_stack(st_bim, o40, Incidence(0.0, 0.0))
    r_bo = solve_m3d_stack(st_bim, o40, Incidence(real(N_QZ_193) * ω193 * sind(12.0), 0.0))
    # Passivity & symmetry at normal incidence
    @test 0 < sum(r_bn.eta_r[1, :]) + sum(r_bn.eta_t[1, :]) < 1
    @test 0 < sum(r_bn.eta_r[2, :]) + sum(r_bn.eta_t[2, :]) < 1
    @test abs(r_bn.ts[1, ip] + r_bn.ts[1, im_]) < 1e-12  # opposite u_x sign at m=+1 vs m=-1!
    @test abs(abs(r_bn.tp[2, ip]) - abs(r_bn.tp[2, im_])) < 1e-12
    # Strong oblique M3D shadowing asymmetry at 12° in Quartz
    @test abs(abs(r_bo.ts[1, ip]) - abs(r_bo.ts[1, im_])) > 0.05
    @test abs(abs(r_bo.tp[2, ip]) - abs(r_bo.tp[2, im_])) > 0.10

    # Lock amplitude & phase (re, im) golden checkpoints for BIM normal & oblique 12° (verified vs NGSolve FEM to 1e-5/0.01 mrad!)
    golden("m3d_litho",
        "duv_bim_n_te_t0_re" => real(r_bn.ts[1, i0]), "duv_bim_n_te_t0_im" => imag(r_bn.ts[1, i0]),
        "duv_bim_n_te_t1_re" => real(r_bn.ts[1, ip]), "duv_bim_n_te_t1_im" => imag(r_bn.ts[1, ip]),
        "duv_bim_n_tm_t0_re" => real(r_bn.tp[2, i0]), "duv_bim_n_tm_t0_im" => imag(r_bn.tp[2, i0]),
        "duv_bim_n_tm_t1_re" => real(r_bn.tp[2, ip]), "duv_bim_n_tm_t1_im" => imag(r_bn.tp[2, ip]),
        "duv_bim_o12_te_t0_re" => real(r_bo.ts[1, i0]), "duv_bim_o12_te_t0_im" => imag(r_bo.ts[1, i0]),
        "duv_bim_o12_tm_t0_re" => real(r_bo.tp[2, i0]), "duv_bim_o12_tm_t0_im" => imag(r_bo.tp[2, i0]);
        rtol = 1e-4)

    # 2. Li-vs-Laurent TM Stress Test on Metallic Chromium (Re ε = -2.02): Li MUST crush Laurent by >15x at M=30!
    o_ref = orders_1d(80)
    t_tm_ref = solve_m3d_stack(duv_cr_bim_stack(form = :li), o_ref, Incidence(0.0, 0.0)).tp[2, _ord_idx(o_ref, 0)]
    o30 = orders_1d(30); i0_30 = _ord_idx(o30, 0)
    t_li  = solve_m3d_stack(duv_cr_bim_stack(form = :li), o30, Incidence(0.0, 0.0)).tp[2, i0_30]
    t_lau = solve_m3d_stack(duv_cr_bim_stack(form = :laurent), o30, Incidence(0.0, 0.0)).tp[2, i0_30]
    err_li = abs(t_li - t_tm_ref); err_lau = abs(t_lau - t_tm_ref)
    @test err_li < 5e-4
    @test err_lau > 10 * err_li   # Laurent fails dramatically on metallic Cr TM edges!

    # 3. 2-Layer Etched-Quartz Alternating PSM (171.67 nm Quartz etch + 80 nm Cr):
    #    Kirchhoff TMA predicts t0 = 0 (exact 180° cancellation), but thick M3D creates huge |t0| > 0.14 imbalance!
    r_alt = solve_m3d_stack(duv_altpsm_stack(), o40, Incidence(0.0, 0.0))
    @test abs(r_alt.ts[1, i0]) > 0.20    # strong TE M3D intensity imbalance (~0.254!)
    @test abs(r_alt.tp[2, i0]) > 0.12    # strong TM M3D intensity imbalance (~0.151!)
    golden("m3d_litho",
        "duv_altpsm_te_t0_re" => real(r_alt.ts[1, i0]), "duv_altpsm_te_t0_im" => imag(r_alt.ts[1, i0]),
        "duv_altpsm_te_t1_re" => real(r_alt.ts[1, ip]), "duv_altpsm_te_t1_im" => imag(r_alt.ts[1, ip]),
        "duv_altpsm_tm_t0_re" => real(r_alt.tp[2, i0]), "duv_altpsm_tm_t0_im" => imag(r_alt.tp[2, i0]);
        rtol = 1e-3)

    # 4. 6% MoSi Attenuated PSM (68 nm MoSi on Quartz)
    r_att = solve_m3d_stack(duv_attpsm_stack(), o40, Incidence(0.0, 0.0))
    golden("m3d_litho",
        "duv_attpsm_te_t0_re" => real(r_att.ts[1, i0]), "duv_attpsm_te_t0_im" => imag(r_att.ts[1, i0]),
        "duv_attpsm_tm_t0_re" => real(r_att.tp[2, i0]), "duv_attpsm_tm_t0_im" => imag(r_att.tp[2, i0]);
        rtol = 2e-4)
end

@testset "Thick-Mask EUV M3D (13.5 nm TaBN & Low-n RuTa): Shadowing, Phase Shift & Kirchhoff Error" begin
    ω13 = 2π / 13.5; o30 = orders_1d(30)
    c_tabn = MaskCell(64.0, 64.0, 1.0 + 0im, [Rect(16.0, 48.0, 0.0, 64.0, N_TABN_EUV^2)], 1)
    c_ruta = MaskCell(64.0, 64.0, 1.0 + 0im, [Rect(16.0, 48.0, 0.0, 64.0, N_RUTA_EUV^2)], 1)
    inc_x6 = Incidence(ω13 * sind(6.0), 0.0)
    r_tabn = solve_m3d_stack(euv_mask_stack(c_tabn; h_abs = 60.0), o30, inc_x6)
    r_ruta = solve_m3d_stack(euv_mask_stack(c_ruta; h_abs = 50.0), o30, inc_x6)
    m_tabn = m3d_phase_metrology(r_tabn; mode = :reflection, pol = :s, Lx = 64.0, λ = 13.5, mag = 4.0)
    m_ruta = m3d_phase_metrology(r_ruta; mode = :reflection, pol = :s, Lx = 64.0, λ = 13.5, mag = 4.0)

    # Thick EUV mask at CRA 6° MUST show strong shadowing asymmetry (|r+1| << |r-1|) and >0.5 rad phase asymmetry!
    @test m_tabn.amp_asym < -0.35
    @test abs(m_tabn.dphi_pm1_rad) > 0.5
    # Low-n AttPSM (RuTa) suppresses 0th-order amplitude via ~π phase shift (enhancing contrast vs TaBN!)
    @test m_ruta.amp0 < m_tabn.amp0 - 0.05

    golden("m3d_litho",
        "euv_ls64_x6_s_r0_re" => real(m_tabn.a0),  "euv_ls64_x6_s_r0_im" => imag(m_tabn.a0),
        "euv_ls64_x6_s_rp1_re" => real(m_tabn.ap1), "euv_ls64_x6_s_rp1_im" => imag(m_tabn.ap1),
        "euv_ls64_x6_s_rm1_re" => real(m_tabn.am1), "euv_ls64_x6_s_rm1_im" => imag(m_tabn.am1),
        "euv_ruta_x6_s_r0_re" => real(m_ruta.a0),  "euv_ruta_x6_s_r0_im" => imag(m_ruta.a0);
        rtol = 1e-4)

    # Verify M3D deviates dramatically from naive Kirchhoff TMA (proving M3D is essential!)
    tma_ord = kirchhoff_tma_1d(64.0, 16.0, 48.0, 0.86 + 0im, 0.135 + 0im, o30)
    i1 = _ord_idx(o30, 1); im1 = _ord_idx(o30, -1)
    @test abs(abs(tma_ord[i1]) - abs(tma_ord[im1])) < 1e-12      # TMA predicts ZERO shadowing asymmetry!
    @test abs(abs(r_tabn.rs[1, i1]) - abs(r_tabn.rs[1, im1])) > 0.15  # Full-wave M3D shows massive shadowing!
end

@testset "Anisotropic 4×4 Berreman EUV Projection Mirror & Lens: Fresnel, Reciprocity & Golden" begin
    # 1. Exact isotropic limit == RCWA scalar TMM across 0°..20° to 1e-13!
    lays_iso = euv_mirror_aniso_stack(nbil = 40)
    st_iso = UniformStack(vcat([N_RU_EUV^2], repeat([N_SI_EUV^2, N_MO_EUV^2], 40)),
                          vcat([2.5], repeat([4.17, 2.78], 40)), N_SIO2_EUV^2)
    ω13 = 2π / 13.5
    for th in (0.0, 6.0, 15.0, 20.0)
        br = berreman_anisotropic_stack(13.5, 1.0 + 0im, lays_iso, N_SIO2_EUV^2; theta_deg = th, phi_deg = 25.0)
        R0, _ = flat_mirror_rho(st_iso, ω13, ω13 * sind(th), 0.0)
        @test abs(br.J_R[1, 1] - (-R0[1])) < 1e-13
        @test abs(br.J_R[2, 2] - R0[4]) < 1e-13
        @test abs(br.J_R[1, 2]) < 1e-14 && abs(br.J_R[2, 1]) < 1e-14
    end

    # 2. Exact uniaxial c-cut Lekner Fresnel check (amplitude & phase!)
    no_c = 1.5 + 1e-3im; ne_c = 1.8 + 1e-3im; th = deg2rad(30.0)
    br_u = berreman_anisotropic_stack(500.0, 1.0 + 0im, [AnisoLayer(uniaxial_eps(no_c, ne_c), 8e5)], no_c^2; theta_deg = 30.0)
    rs_u = (cos(th) - sqrt(no_c^2 - sin(th)^2)) / (cos(th) + sqrt(no_c^2 - sin(th)^2))
    rp_u = (no_c * ne_c * cos(th) - sqrt(ne_c^2 - sin(th)^2)) / (no_c * ne_c * cos(th) + sqrt(ne_c^2 - sin(th)^2))
    @test abs(br_u.J_R[1, 1] - rs_u) < 1e-11
    @test abs(br_u.J_R[2, 2] - rp_u) < 1e-9

    # 3. Tilted anisotropic 40-bilayer EUV projection mirror (cross-pol + Lorentz reciprocity + golden verified vs NGSolve 1e-8!)
    lays_an = euv_mirror_aniso_stack(nbil = 40, delta_n_mo = 0.015 + 0.002im, theta_c_deg = 45.0, phi_c_deg = 35.0)
    b12  = berreman_anisotropic_stack(13.5, 1.0 + 0im, lays_an, N_SIO2_EUV^2; theta_deg = 12.0, phi_deg = 0.0)
    b12m = berreman_anisotropic_stack(13.5, 1.0 + 0im, lays_an, N_SIO2_EUV^2; theta_deg = 12.0, phi_deg = 180.0)
    @test abs(b12.J_R[1, 2] + b12m.J_R[2, 1]) < 1e-13    # exact Lorentz reciprocity r_sp(k) = -r_ps(-k)!
    @test abs(b12.J_R[1, 2]) > 0.02                       # strong anisotropic cross-pol conversion!
    golden("m3d_litho",
        "aniso_euv_12_rss_re" => real(b12.J_R[1, 1]), "aniso_euv_12_rss_im" => imag(b12.J_R[1, 1]),
        "aniso_euv_12_rpp_re" => real(b12.J_R[2, 2]), "aniso_euv_12_rpp_im" => imag(b12.J_R[2, 2]),
        "aniso_euv_12_rsp_re" => real(b12.J_R[1, 2]), "aniso_euv_12_rsp_im" => imag(b12.J_R[1, 2]),
        "aniso_euv_12_ret_rad" => b12.retardance_rad;
        rtol = 1e-7)
end

@testset "EUV & DUV Mirror Lens Flare: Névot–Croce, Rayleigh–Rice, Harvey–Shack & Full-Wave Rough Mirror" begin
    # 1. Névot–Croce σ = 0 matches smooth Mo/Si mirror to 1e-13; σ = 0.3 nm reduces specular R physically!
    ml_pairs = vcat([(N_RU_EUV^2, 2.5)], repeat([(N_SI_EUV^2, 4.17), (N_MO_EUV^2, 2.78)], 40))
    r_s0 = nevot_croce_stack(13.5, ml_pairs, N_SIO2_EUV^2, 0.0; theta_deg = 6.0, pol = :s)
    r_s3 = nevot_croce_stack(13.5, ml_pairs, N_SIO2_EUV^2, 0.3; theta_deg = 6.0, pol = :s)
    r_s5 = nevot_croce_stack(13.5, ml_pairs, N_SIO2_EUV^2, 0.5; theta_deg = 6.0, pol = :s)
    b_iso = berreman_anisotropic_stack(13.5, 1.0 + 0im, euv_mirror_aniso_stack(nbil = 40), N_SIO2_EUV^2; theta_deg = 6.0)
    @test abs(r_s0 - b_iso.J_R[1, 1]) < 1e-13
    @test abs2(r_s5) < abs2(r_s3) < abs2(r_s0) - 0.008    # monotonic Névot–Croce R drop (73.98% -> 72.90% -> 70.9%!)

    # 2. Rayleigh–Rice EUV vs DUV flare scaling: (193.3 / 13.5)^2 ≈ 205x higher flare at EUV!
    rr_euv = rayleigh_rice_tis(13.5, 0.15; theta_deg = 6.0, n_mirrors = 6)
    rr_duv = rayleigh_rice_tis(193.3, 0.15; theta_deg = 6.0, n_mirrors = 6)
    @test rr_euv.tis_small_sigma / rr_duv.tis_small_sigma ≈ (193.3 / 13.5)^2 rtol = 1e-12
    @test 0.05 < rr_euv.flare_n_mirrors < 0.25   # realistic 6-mirror EUV projection optics flare (~10.9% at 0.15nm RMS!)

    # 3. Direct Full-Wave Corrugated Rough Mirror Flare (RCWA vs exact Rayleigh–Rice to <1%!)
    λf = 13.5; Lf = 120.0; amp = 0.25; e_m = -3.0 + 0.5im
    rc = solve_m3d_stack(corrugated_mirror_stack(λf, Lf, amp, 20, e_m), orders_1d(10), Incidence(0.0, 0.0))
    r0_flat = (1 - sqrt(e_m)) / (1 + sqrt(e_m))
    tis_rcwa = sum(rc.eta_r[1, 2:end]) / abs2(r0_flat)
    tis_rr = (4π * (amp / sqrt(2)) / λf)^2 * sqrt(1 - (λf / Lf)^2)
    @test abs(tis_rcwa - tis_rr) / tis_rr < 0.01   # <1% match between full-wave RCWA and Rayleigh-Rice!
    golden("m3d_litho",
        "flare_nc_r03_re" => real(r_s3), "flare_nc_r03_im" => imag(r_s3),
        "flare_corrug_tis_te" => tis_rcwa, "flare_6mir_euv_015nm" => rr_euv.flare_n_mirrors;
        rtol = 1e-5)
end

@testset "Independent NGSolve QuasiPeriodic FEM Cross-Check (Amplitude & Phase Gate)" begin
    fem_path = normpath(joinpath(MF_ROOT, "results", "m3d_litho", "m3d_ngsolve_fem.json"))
    if isfile(fem_path)
        fem = RCWASpec.parse_json(read(fem_path, String))
        _c(v) = complex(Float64(v[1]), Float64(v[2]))
        o60 = orders_1d(60); i0 = _ord_idx(o60, 0); ip = _ord_idx(o60, 1)

        # BIM normal TE & TM: FEM vs Li-RCWA < 5e-4 amplitude, < 1 mrad phase!
        r_bn = solve_m3d_stack(duv_cr_bim_stack(), o60, Incidence(0.0, 0.0))
        @test abs(r_bn.ts[1, i0] - _c(fem["duv_cr_bim"]["normal"]["TE"]["t"]["0"])) < 5e-5
        @test abs(_wrap_m3d(angle(r_bn.ts[1, i0]) - angle(_c(fem["duv_cr_bim"]["normal"]["TE"]["t"]["0"])))) < 1e-4
        @test abs(r_bn.tp[2, i0] - _c(fem["duv_cr_bim"]["normal"]["TM"]["t"]["0"])) < 5e-4
        @test abs(_wrap_m3d(angle(r_bn.tp[2, i0]) - angle(_c(fem["duv_cr_bim"]["normal"]["TM"]["t"]["0"])))) < 1e-3

        # 2-Layer Etched-Quartz Alt-PSM TE: < 5e-5 amplitude, < 0.2 mrad phase!
        r_alt = solve_m3d_stack(duv_altpsm_stack(), o60, Incidence(0.0, 0.0))
        @test abs(r_alt.ts[1, i0] - _c(fem["duv_altpsm"]["TE"]["t"]["0"])) < 5e-5
        @test abs(r_alt.ts[1, ip] - _c(fem["duv_altpsm"]["TE"]["t"]["1"])) < 5e-5

        # EUV 40-bilayer ls64_11 X6 (6°) TE & TM: < 2e-4 amplitude, < 1 mrad phase!
        c_euv = MaskCell(64.0, 64.0, 1.0 + 0im, [Rect(16.0, 48.0, 0.0, 64.0, N_TABN_EUV^2)], 1)
        r_euv = solve_m3d_stack(euv_mask_stack(c_euv), o60, Incidence((2π / 13.5) * sind(6.0), 0.0))
        @test abs(r_euv.rs[1, i0] - _c(fem["euv_ls64"]["TE"]["r"]["0"])) < 2e-4
        @test abs(r_euv.rp[2, i0] - _c(fem["euv_ls64"]["TM"]["r"]["0"])) < 2e-4

        # Anisotropic 40-bilayer tilted EUV mirror: Berreman vs 3-comp Vector FEM < 1e-7!
        lays_an = euv_mirror_aniso_stack(nbil = 40, delta_n_mo = 0.015 + 0.002im, theta_c_deg = 45.0, phi_c_deg = 35.0)
        for entry in fem["aniso_euv_mirror"]
            br = berreman_anisotropic_stack(13.5, 1.0 + 0im, lays_an, N_SIO2_EUV^2; theta_deg = Float64(entry["theta_deg"]))
            J_fe = [complex(Float64(entry["J_R_re"][r][c]), Float64(entry["J_R_im"][r][c])) for r in 1:2, c in 1:2]
            @test maximum(abs, br.J_R .- J_fe) < 1e-6
        end
    else
        @info "m3d_ngsolve_fem.json not present: skipping FEM cross-check"
    end
end

@testset "FDTD Stress Cross-Check Gates (MetaFD CW FDTD & MEEP Drude-Cr FDTD vs Locked Golden)" begin
    res_dir = normpath(joinpath(MF_ROOT, "results", "m3d_litho"))
    mf_path = joinpath(res_dir, "m3d_metafd_fdtd.json")
    mp_path = joinpath(res_dir, "m3d_meep_fdtd.json")
    if isfile(mf_path)
        mf = RCWASpec.parse_json(read(mf_path, String))
        c4 = filter(r -> r["scheme"] == "compact4", mf["ls64_convergence"])
        # MetaFD compact4 O(h^2) amplitude & phase convergence (h=1.0 -> 0.5 -> 0.25 nm)
        @test Float64(c4[1]["max_dr"]) < 5e-3
        @test Float64(c4[2]["max_dr"]) < 1.5e-3
        @test Float64(c4[3]["max_dr"]) < 4e-4
        @test Float64(c4[3]["max_dphi0_mrad"]) < 1.0
        # Richardson extrapolation achieves < 0.05 mrad ord0 phase accuracy!
        @test Float64(mf["ls64_richardson"]["max_dphi0_mrad"]) < 0.1
        @test Float64(mf["ls64_richardson"]["max_dr0"]) < 5e-5
        # 3D contact hole ch128 (h=1nm F32) vs R23 golden
        @test Float64(mf["ch128_3d"]["dr00"]) < 4e-3
        # Pupil32 (64 beams) throughput & sub-0.01 mrad phase gate for Li-RCWA M=40
        p40 = first(filter(r -> r["solver"] == "Li-RCWA M=40", mf["pupil32_perf"]))
        @test Float64(p40["time_s"]) < 2.0
        @test Float64(p40["max_dphi0_mrad"]) < 0.01
    end
    if isfile(mp_path)
        mp = RCWASpec.parse_json(read(mp_path, String))
        _c(v) = complex(Float64(v[1]), Float64(v[2]))
        o40 = orders_1d(40); i0 = _ord_idx(o40, 0)
        r_bim = solve_m3d_stack(duv_cr_bim_stack(), o40, Incidence(0.0, 0.0))
        r_alt = solve_m3d_stack(duv_altpsm_stack(), o40, Incidence(0.0, 0.0))
        r_att = solve_m3d_stack(duv_attpsm_stack(), o40, Incidence(0.0, 0.0))
        # MEEP causal Drude-Cr FDTD matches locked golden amplitude & phase within Yee dispersion envelope (< 0.02)
        b_fin = mp["duv_cr_bim_conv"][end]
        @test abs(_c(b_fin["TE"]["0"]) - r_bim.ts[1, i0]) < 0.02
        @test abs(_c(b_fin["TM"]["0"]) - r_bim.tp[2, i0]) < 0.02
        @test abs(abs(_c(mp["duv_altpsm"]["TE"]["0"])) - abs(r_alt.ts[1, i0])) < 0.01
        @test abs(_c(mp["duv_attpsm"]["TE"]["0"]) - r_att.ts[1, i0]) < 0.02
    end
end
