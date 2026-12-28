# Cross-solver EM verification (MetaFD vs MEEP & AWS Palace fixtures), multi-material/temperature dispersion,
# dual-polarization 3D waveguide & multilayer walls, LER dissipation, complete 10-estimator SP 800-90B + extended PRNG tests,
# and upgraded path-matched PIC layout checks. Golden: test/golden/billiard_verify.toml.
using MetaFD, LinearAlgebra, SparseArrays, SpecialFunctions, Random, Statistics, KernelAbstractions, TOML, SHA
for f in ("fdtd2d_te.jl", "pic2d.jl", "pic_trans.jl", "billiard.jl", "billiard_wave.jl", "billiard_nist.jl", "billiard_pic.jl", "billiard_pic3d.jl")
    addon(f)
end

const EM_REFS = TOML.parsefile(joinpath(@__DIR__, "fixtures", "billiard_em_refs.toml"))

@testset "billiard verify: multi-material & temperature optical constants + TMM vs AWS Palace" begin
    # Temperature scaling of metal Drude damping increases Re(n) (absorption) monotonically with T
    for m in (:Cu, :Al, :Ag, :Au, :Ti)
        n_cold = bl_metal_n(m, 0.94, -40.0); n_room = bl_metal_n(m, 0.94, 25.0); n_hot = bl_metal_n(m, 0.94, 125.0)
        @test real(n_cold) < real(n_room) < real(n_hot)
        @test n_room ≈ bl_metal_n(m, 0.94) rtol = 1e-12
    end
    # Dielectric temperature models
    @test bp_mat_n(:Si, 1.55, 125.0) > bp_mat_n(:Si, 1.55, 25.0) > bp_mat_n(:Si, 1.55, -40.0)
    @test bp_mat_n(:Si, 1.55, 25.0) ≈ 3.4777 atol = 5e-3
    @test bp_mat_n(:Al2O3, 0.94, 25.0) ≈ 1.75
    @test bp_mat_n(:Air, 0.94, 125.0) == 1.0
    @test_throws ArgumentError bp_mat_n(:Unobtainium, 0.94)

    # Exact TMM vs AWS Palace 3D FEM (8 points: Cu(T), Al2O3/Cu, TaN/Cu @ 940nm; Al(T) @ 1550nm)
    pw = EM_REFS["palace_wall_temp"]
    for (i, T_C) in enumerate(pw["temps_C"])
        r_cu = bl_tmm_reflect(bp_mat_n(:SiN, 0.94, T_C), [], bl_metal_n(:Cu, 0.94, T_C), 0.0, :E; lam = 0.94)
        r_al = bl_tmm_reflect(bp_mat_n(:SiN, 1.55, T_C), [], bl_metal_n(:Al, 1.55, T_C), 0.0, :E; lam = 1.55)
        @test r_cu ≈ pw["cu_940_bare_R"][i] atol = 5e-5
        @test r_al ≈ pw["al_1550_bare_R"][i] atol = 5e-5
    end
    r_al2o3 = bl_tmm_reflect(bp_mat_n(:SiN, 0.94, 25.0), [(bl_metal_n(:Al2O3, 0.94, 25.0), 0.005)], bl_metal_n(:Cu, 0.94, 25.0), 0.0, :E; lam = 0.94)
    r_tan10 = bl_tmm_reflect(bp_mat_n(:SiN, 0.94, 25.0), [(bl_metal_n(:TaN, 0.94, 25.0), 0.010)], bl_metal_n(:Cu, 0.94, 25.0), 0.0, :E; lam = 0.94)
    @test r_al2o3 ≈ pw["cu_940_al2o3_5nm_T25_R"] atol = 5e-5
    @test r_tan10 ≈ pw["cu_940_tan_10nm_T25_R"] atol = 5e-5
    # Verify H-pol vs E-pol TMM agrees with bl_fresnel for bare wall and angle-averaged mean
    n1 = bp_mat_n(:SiN, 0.94, 25.0); nm = bl_metal_n(:Cu, 0.94, 25.0)
    @test bl_tmm_reflect(n1, [], nm, 0.7, :H; lam = 0.94) ≈ bl_fresnel(n1, nm, 0.7, :H) rtol = 1e-10
    @test bl_tmm_mean(n1, [], nm, :E; lam = 0.94, m = 400) ≈ bl_reflect(n1, nm, :E; m = 400) rtol = 1e-6
    # Barrier thickness phase sensitivity (d > 0 changes R for thick dielectric layer)
    r_thick = bl_tmm_reflect(n1, [(1.75 + 0.0im, 0.14)], nm, 0.0, :E; lam = 0.94)
    @test abs(r_thick - pw["cu_940_bare_R"][2]) > 5e-3
    golden("billiard_verify", "tmm_cu940_25" => pw["cu_940_bare_R"][2], "tmm_tan10" => r_tan10, "tmm_al1550_25" => pw["al_1550_bare_R"][2])
end

@testset "billiard verify: dual-pol 3D modes & temp drift vs MEEP and AWS Palace" begin
    for (lam, tf, wg, h, hz, mkey, pkey) in (
        (0.94, 0.50, 0.38, 0.04, 0.05, "meep_guide_940",  "palace_guide_940"),
        (1.55, 0.80, 0.65, 0.05, 0.05, "meep_guide_1550", "palace_guide_1550"),
    )
        for pol in (:TM, :TE)
            pstr = lowercase(string(pol))
            mp = EM_REFS[mkey]["$(pstr)_neff"]; pl = EM_REFS[pkey]["$(pstr)_neff_s21"]
            ns = Float64[]
            for (i, T_C) in enumerate((-40.0, 25.0, 125.0))
                n1 = bp_mat_n(:SiN, lam, T_C); n2 = bp_mat_n(:SiO2, lam, T_C)
                nu = 2 * round(Int, 1.5 / h) + 1
                md = bp3_mode(wg, (nu - 1) / 2 * h, nu, h, hz, round(Int, (tf / 2 + 1.8) / hz); lam, n1, n2, t_film = tf, pol)
                @test md.residual < 1e-10
                @test pol == :TM ? md.inplane < 0.05 : md.inplane > 20.0
                @test abs(md.n - mp[i]) < 5e-3
                @test abs(md.n - pl[i]) < 6e-3
                push!(ns, md.n)
            end
            dndT_mf = (ns[3] - ns[1]) / 165.0; dndT_mp = (mp[3] - mp[1]) / 165.0; dndT_pl = (pl[3] - pl[1]) / 165.0
            @test dndT_mf ≈ dndT_mp rtol = 0.03
            @test dndT_mf ≈ dndT_pl rtol = 0.04
        end
    end
    # 3D FDTD straight waveguide unitary transmission for :TE (PMC at z=0)
    w = 0.38; Lx = 5.0; Ly = 7.0; xc = Lx / 2
    q, res, _ = bp3_run((x, y) -> abs(x - xc) <= w / 2, Lx, Ly, 0.05;
                        srcs = [(:y, 1.8, xc, w)], mons = [(:y, 2.5, xc, w), (:y, 4.8, xc, w)],
                        Tend = 55.0, hz = 0.05, t_film = 0.50, pol = :TE, hs = 1.1)
    @test abs2(q[2][1] / q[1][1]) ≈ 1.0 atol = 5e-4
    @test abs2(q[1][2] / q[1][1]) < 2e-4
    @test res < 2e-3
    golden("billiard_verify", "te_straight_T" => abs2(q[2][1] / q[1][1]))
end

@testset "billiard verify: 3D multilayer walls (barriers & 1550 nm Al) vs FDTD & MEEP" begin
    # Bare 940 nm Cu matches bp3_wall_exact identically
    w0 = bp3_wall_exact(; deg = 30.0, dz = 0.05)
    w1 = bp3_multilayer_wall([], z -> complex(bl_metal_n(:Cu, BP.lam)^2); deg = 30.0, pol = :TM, dz = 0.05)
    @test w1.R ≈ w0.R rtol = 1e-10
    @test w1.other ≈ w0.other rtol = 1e-10
    # 10 nm TaN destroys Cu reflectance; 5 nm Al2O3 preserves it; 1550 nm bare Al exceeds Cu with zero 2nd-mode loss
    r_tan = bp3_multilayer_wall([(z -> complex(bl_metal_n(:TaN, 0.94, 25.0)^2), 0.010)], z -> complex(bl_metal_n(:Cu, 0.94, 25.0)^2); deg = 0.0, dz = 0.05)
    r_a2o = bp3_multilayer_wall([(z -> complex(bl_metal_n(:Al2O3, 0.94, 25.0)^2), 0.005)], z -> complex(bl_metal_n(:Cu, 0.94, 25.0)^2); deg = 0.0, dz = 0.05)
    r_al  = bp3_multilayer_mean([], z -> complex(bl_metal_n(:Al, 1.55, 25.0)^2); m = 32, dz = 0.05, t = 0.80, lam = 1.55, n1 = bp_mat_n(:SiN, 1.55, 25.0), n2 = bp_mat_n(:SiO2, 1.55, 25.0))
    @test r_tan.R < 0.78 && r_a2o.R > 0.93
    @test r_al.R_mean > 0.95 && r_al.other_mean < 1e-6
    # Thick dielectric spacer shifts phase (kills R-matrix phase mutation)
    r_sp = bp3_multilayer_wall([(z -> complex(1.75^2), 0.14)], z -> complex(bl_metal_n(:Cu, 0.94, 25.0)^2); deg = 0.0, dz = 0.05)
    @test abs(r_sp.R - r_a2o.R) > 5e-3
    # Temperature slope dR(-40->125 C) matches MEEP wall_temp & 3D FDTD
    r_al_m40 = bp3_multilayer_wall([], z -> complex(bl_metal_n(:Al, 1.55, -40.0)^2); deg = 0.0, dz = 0.05, t = 0.80, lam = 1.55, n1 = bp_mat_n(:SiN, 1.55, -40.0), n2 = bp_mat_n(:SiO2, 1.55, -40.0)).R
    r_al_125 = bp3_multilayer_wall([], z -> complex(bl_metal_n(:Al, 1.55, 125.0)^2); deg = 0.0, dz = 0.05, t = 0.80, lam = 1.55, n1 = bp_mat_n(:SiN, 1.55, 125.0), n2 = bp_mat_n(:SiO2, 1.55, 125.0)).R
    dR_mp = EM_REFS["meep_wall_temp"]["al_1550_R"][3] - EM_REFS["meep_wall_temp"]["al_1550_R"][1]
    @test (r_al_125 - r_al_m40) < -0.006 && abs((r_al_125 - r_al_m40) - dR_mp) < 1.5e-3
    # 1D-x 3D FDTD normal-incidence Al wall temperature shift
    fd(T_C) = (q, _, _) = bp3_run((x, y) -> y < 6.0, 0.0, 10.0, 0.025; srcs = [(:y, 1.9, 0.0, Inf)], mons = [(:y, 2.8, 0.0, Inf)],
                                  metal = (x, y) -> 6.0 <= y < 6.3, metal_n = bl_metal_n(:Al, 1.55, T_C), Tend = 90.0, hz = 0.05, t_film = 0.80,
                                  lam = 1.55, n1 = bp_mat_n(:SiN, 1.55, T_C), n2 = bp_mat_n(:SiO2, 1.55, T_C))
    rfd_cold = abs2(fd(-40.0)[1][1][2] / fd(-40.0)[1][1][1]); rfd_hot = abs2(fd(125.0)[1][1][2] / fd(125.0)[1][1][1])
    @test rfd_cold > rfd_hot + 0.005
    golden("billiard_verify", "wall_al1550_mean" => r_al.R_mean, "wall_al2o3_R0" => r_a2o.R, "wall_tan10_R0" => r_tan.R)
end

@testset "billiard verify: LER waveguide & cavity dissipation vs MEEP & Payne-Lacey" begin
    # Analytic Payne-Lacey scales strictly as rms^2 and doubles for 2 sidewalls
    pl15 = bp_payne_lacey(0.38, bp_slab_neff(0.94), bp_mat_n(:SiO2, 0.94), 0.94, 0.015, 0.08; pol = :TM)
    pl30 = bp_payne_lacey(0.38, bp_slab_neff(0.94), bp_mat_n(:SiO2, 0.94), 0.94, 0.030, 0.08; pol = :TM)
    @test pl30 / pl15 ≈ 4.0 rtol = 1e-10
    @test 120.0 < pl15 < 200.0
    # 3D FDTD LER sinusoidal grating matches MEEP 3D FDTD (0.2727 dB at amp=0.030, per=0.70, L=6.0)
    r_sin = bp3_ler_guide(0.38, 6.0; sinusoid = (0.030, 0.70), pol = :TM, h = 0.05, hz = 0.05)
    @test r_sin.loss_dB ≈ EM_REFS["meep_ler_guide"]["sin_tm_loss_dB"] atol = 0.04
    @test r_sin.loss_dB > 0.20
    # 2D cavity rough_loss dissipates energy cleanly on both outer walls and central disc
    t = bl_regular(6, 0.76); om = 20.0; f0(x, y) = exp(-((x - 0.8)^2 + (y - 0.1)^2) / 0.04) * cos(om * x)
    run_E(rl) = (C = BWCavity(t, 0.03; wall = (0.0, 0.0), rough_loss = rl); S = BWState(C, f0, f0); e0 = bw_energy(S, C); for _ in 1:300; bw_step!(S, C); end; bw_energy(S, C) / e0)
    e_clean = run_E(0.0); e_outer = run_E((w, s) -> w > 0 ? 0.025 : 0.0); e_disc = run_E((w, s) -> w == 0 ? 0.025 : 0.0)
    @test abs(e_clean - 1.0) < 2e-3
    @test e_outer < 0.92 && e_disc < 0.96
    # Anisotropic secret-bit capacity decreases when correlated noise is added
    rng = Xoshiro(9); H0 = randn(rng, ComplexF64, 4, 3); J = randn(rng, ComplexF64, 12, 8); u = randn(rng, 24)
    c0 = bp_channel_bits_aniso(J, H0, 1e-4, u, 0.0); c1 = bp_channel_bits_aniso(J, H0, 1e-4, u, 1e-2)
    @test c0 ≈ bp_channel_bits(J, H0, 1e-4) rtol = 1e-6
    @test c1 < c0 - 0.5
    golden("billiard_verify", "ler_pl15" => pl15, "ler_sin_dB_h05" => r_sin.loss_dB)
end

@testset "billiard verify: Sinai cavity eigenmodes vs AWS Palace 3D FEM" begin
    for (r, h, s, pal) in ((0.40, 0.025, 75.0, EM_REFS["palace_cavity_eigen"]["r40_k2"]),
                           (0.76, 0.015, 390.0, EM_REFS["palace_cavity_eigen"]["r76_k2"]))
        G = BWGrid(BWDomain(bl_regular(6, r)), h; order = 4); A, _ = bw_matrix(G)
        ev = filter(x -> x > 10.0, bw_eigs(A, s, 80))[1:length(pal)]
        @test maximum(abs(ev[i] - pal[i]) / pal[i] for i in eachindex(pal)) < 2.5e-3
    end
end

@testset "billiard verify: all 10 NIST SP 800-90B estimators & extended PRNG suite" begin
    rng = Xoshiro(42)
    iid_syms = rand(rng, 0:15, 20_000); iid_bits = bw_unpack(iid_syms, 4)
    r_iid = bw_sp90b_all(iid_bits; syms = iid_syms)
    @test r_iid.H_bit > 0.75 && r_iid.bit.mcv > 0.97 && r_iid.bit.multimcw > 0.97 && r_iid.bit.lag > 0.97 && r_iid.bit.multimmc > 0.96 && r_iid.bit.lz78y > 0.97
    @test r_iid.H_sym > 3.65 && r_iid.sym.multimcw > 3.88 && r_iid.sym.lag > 3.88 && r_iid.sym.multimmc > 3.88 && r_iid.sym.lz78y > 3.88
    # Biased & periodic controls must be caught by compression, MultiMCW, Lag, MultiMMC, and LZ78Y
    bias_bits = [rand(rng) < 0.75 ? 1 : 0 for _ in 1:60_000]
    r_bias = bw_sp90b_all(bias_bits)
    @test 0.38 < r_bias.bit.multimcw < 0.44 && 0.38 < r_bias.bit.multimmc < 0.44 && 0.38 < r_bias.bit.lz78y < 0.48
    @test r_bias.bit.compression < 0.35 && r_bias.bit.compression < r_iid.bit.compression - 0.3
    # Non-stationary bias switches halfway -> MultiMCW beats static MCV
    sw_bits = vcat([rand(rng) < 0.85 ? 1 : 0 for _ in 1:15_000], [rand(rng) < 0.15 ? 1 : 0 for _ in 1:15_000])
    @test bw_multimcw(sw_bits) < 0.35 && bw_mcv(sw_bits) > 0.90
    per_bits = [((i % 4) in (0, 1)) ? 1 : 0 for i in 1:20_000]
    @test bw_lag(per_bits) < 0.01 && bw_multimmc(per_bits) < 0.01 && bw_lz78y(per_bits) < 0.01 && bw_compression(per_bits) < 0.10
    # Compression variance bound check: IID compression < 1.0 (fails if sigma=0 disables confidence bound)
    @test r_iid.bit.compression < 0.96

    # Extended 7-test Diehard/TestU01-class PRNG battery
    e_iid = BitVector(rand(Xoshiro(77), Bool, 300_000))
    res_iid = bl_extended_suite(e_iid)
    @test count(p -> p >= 0.01, values(res_iid)) == 7
    # Raw Sinai r=0.76 bits 1..8 must fail heavily; bits 9..16 must pass
    t76 = bl_regular(6, 0.76); seq = bl_sequence(t76, 0.2718281828, 0.3141592653, 37_500)
    res_b18 = bl_extended_suite(bl_bits(seq, 8; drop = 0))
    res_b916 = bl_extended_suite(bl_bits(seq, 8; drop = 8))
    @test count(p -> p < 1e-4, values(res_b18)) >= 5
    @test count(p -> p >= 0.01, values(res_b916)) >= 6
    # Low-rank / linear / correlated synthetic streams caught by rank64, birthday, autocorr
    e_lowrank = copy(e_iid); for i in 64:64:length(e_lowrank); e_lowrank[i] = e_lowrank[i - 1] ⊻ e_lowrank[i - 2]; end
    @test bl_rank64_test(e_lowrank) < 1e-6
    e_corr = BitVector(undef, 100_000); e_corr[1] = true; for i in 2:100_000; e_corr[i] = rand(rng) < 0.65 ? e_corr[i - 1] : !e_corr[i - 1]; end
    @test bl_autocorr_test(e_corr) < 1e-10
    golden("billiard_verify", "sp90b_iid_Hbit" => r_iid.H_bit, "sp90b_iid_Hsym" => r_iid.H_sym)
end

@testset "billiard verify: upgraded path-matched & passive-off PIC layouts" begin
    root = normpath(joinpath(@__DIR__, "..", "..", ".."))
    for (fn, tap_exp) in (("billiard.toml", 0.1371), ("billiard_1550.toml", 0.2285))
        p = joinpath(root, "billiard_pic", "out", fn)
        isfile(p) || continue
        J = TOML.parsefile(p)
        m = J["matching"]
        @test m["feed_spread_um"] <= 0.5
        @test m["read_spread_um"] <= 0.5
        @test m["lo_spread_um"] <= 0.5
        @test m["sig_lo_mismatch_um"] <= 1.0
        @test m["tap_offset_um"] ≈ tap_exp atol = 5e-3
        @test m["hg_width_um"] >= 30.0
    end
end
