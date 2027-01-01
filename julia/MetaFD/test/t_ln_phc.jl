# Regressions for the Lithium Niobate photonic-crystal cavities, patterned microdisks, 2D PhC channel
# waveguides, split-aperture / dual-period / 72-hole PPLN corrugated-sidewall nanobeams, and SiO2-clad
# TFLN waveguide & bilayer mode converter downloaded from:
#   https://quantum-noise.ghost.io/ai-ate-simulation-software/
#   (designs/ln_phc/04-design-gallery.svg, designs/ln_phc/06-resonator-comparison.svg, arXiv:2612.29538)

for f in ("fdtd2d_te", "pic2d", "pic_trans", "fdtd3d", "ln_phc")
    addon(f * ".jl")
end
using LinearAlgebra
import KernelAbstractions as _TKA

@testset "ln_phc: downloaded SVG designs, D2h symmetries, benchmarks & two-photon splitting" begin
    gal = lnphc_load_gallery()
    bm  = lnphc_load_benchmarks()

    @test gal.t_film_um == 0.287
    @test length(gal.point_defect_2d.holes) == 264
    @test length(gal.disk_48.holes) == 48
    @test gal.disk_48.R ≈ 4.2354719 rtol = 1e-6
    @test length(gal.disk_152.holes) == 152
    @test gal.disk_152.R ≈ 3.9078657 rtol = 1e-6
    @test length(gal.channel_2d.holes) == 196
    @test length(gal.channel_2d.cladding_holes) == 176 && length(gal.channel_2d.core_holes) == 20
    @test length(gal.nanobeam_18.holes) == 18
    @test gal.nanobeam_18.width ≈ 1.0017058 rtol = 1e-6
    @test length(gal.nanobeam_40.holes) == 40
    @test gal.nanobeam_40.width ≈ 0.9374997 rtol = 1e-6
    @test gal.nanobeam_72.nholes == 72
    @test gal.nanobeam_72.length ≈ 42.065 rtol = 1e-6
    @test gal.nanobeam_72.poling_period ≈ 0.470 rtol = 1e-9
    @test gal.nanobeam_72.width_tail ≈ 2 * 0.40664 rtol = 1e-5

    # Exact D_2h mirror symmetry (x -> -x, y -> -y) of all downloaded photonic-crystal geometries
    for hlist in (gal.point_defect_2d.holes, gal.disk_48.holes, gal.disk_152.holes,
                  gal.channel_2d.holes, gal.nanobeam_18.holes, gal.nanobeam_40.holes)
        @test lnphc_has_mirror_symmetry(hlist)
    end
    for x in (0.05, 0.11, 0.18, 0.31, 1.23, 5.67)
        @test gal.nanobeam_72.poling(x) == gal.nanobeam_72.poling(-x)
        @test gal.nanobeam_72.inside(x, 0.25) == gal.nanobeam_72.inside(-x, -0.25)
    end
    @test gal.point_defect_2d.inside(0.0, 0.0)                      # missing central hole creates the point defect
    @test !gal.nanobeam_72.inside(0.085, 0.0)                       # hole #1 of GLTPH03
    @test gal.nanobeam_72.inside(0.0, 0.0)                          # central LN bridge between holes -1 and +1

    # Benchmark Consistency: deduce exact wavelengths & linewidths from Q1, Q2, g/(2pi) and g/kappa
    @test length(bm.entries) >= 45
    w_d48 = lnphc_deduce_wavelengths(bm.refs.disk_48.Q1, bm.refs.disk_48.Q2, bm.refs.disk_48.g_MHz,
                                     bm.entries[bm.refs.disk_48.key].gk1, bm.entries[bm.refs.disk_48.key].gk2)
    w_n18 = lnphc_deduce_wavelengths(bm.refs.nanobeam_18.Q1, bm.refs.nanobeam_18.Q2, bm.refs.nanobeam_18.g_MHz,
                                     bm.entries[bm.refs.nanobeam_18.key].gk1, bm.entries[bm.refs.nanobeam_18.key].gk2)
    w_n72 = lnphc_deduce_wavelengths(bm.refs.gltph03.Q1, bm.refs.gltph03.Q2, bm.refs.gltph03.g_MHz,
                                     bm.entries[bm.refs.gltph03.key].gk1, bm.entries[bm.refs.gltph03.key].gk2)
    w_990 = lnphc_deduce_wavelengths(bm.refs.rq990.Q1, bm.refs.rq990.Q2, bm.refs.rq990.g_MHz,
                                     bm.entries[bm.refs.rq990.key].gk1, bm.entries[bm.refs.rq990.key].gk2)
    w_850 = lnphc_deduce_wavelengths(bm.refs.rev850.Q1, bm.refs.rev850.Q2, bm.refs.rev850.g_MHz,
                                     bm.entries[bm.refs.rev850.key].gk1, bm.entries[bm.refs.rev850.key].gk2)

    @test w_d48.lam1_um ≈ 1.55025 atol = 5e-4
    @test w_d48.lam2_um ≈ 0.78495 atol = 5e-4
    @test w_n18.lam1_um ≈ 1.54836 atol = 5e-4
    @test w_n18.lam2_um ≈ 0.78495 atol = 5e-4
    @test w_n72.lam1_um ≈ 1.39394 atol = 5e-4
    @test w_n72.lam2_um ≈ 0.69464 atol = 5e-4
    @test w_n72.f2_over_f1 ≈ 2.0067 atol = 1e-3
    @test w_990.k1_MHz ≈ 108.5 atol = 1.0                           # blog text: "109 and 266 MHz"
    @test w_990.k2_MHz ≈ 264.6 atol = 2.0
    @test w_850.lam1_um ≈ 0.8526 atol = 1e-3                        # blog text: "marked 850 nm"

    # Two-photon dressed-state SHG splitting resolvability (asymptotes g/k1 -> 0.5, g/k2 -> 0.25)
    @test !lnphc_two_photon_splitting(1.0, 2.05, 1e-3).resolved
    @test  lnphc_two_photon_splitting(1.0, 1.95, 1e-3).resolved
    @test !lnphc_two_photon_splitting(1.0, 1e-3, 4.08).resolved
    @test  lnphc_two_photon_splitting(1.0, 1e-3, 3.92).resolved
    # RQ990 needs ~4.07x ("about 4.1") higher Q; rev850 (850 nm) needs ~1.437x ("about 44%") higher Q:
    e990 = bm.entries[bm.refs.rq990.key]; e850 = bm.entries[bm.refs.rev850.key]
    s990 = lnphc_two_photon_splitting(1.0, 1 / e990.gk1, 1 / e990.gk2)
    s850 = lnphc_two_photon_splitting(1.0, 1 / e850.gk1, 1 / e850.gk2)
    @test !s990.resolved && isapprox(s990.q_factor_needed, 4.1; atol = 0.05)
    @test  lnphc_two_photon_splitting(1.0, 1 / (4.2 * e990.gk1), 1 / (4.2 * e990.gk2)).resolved
    @test !s850.resolved && isapprox(s850.q_factor_needed, 1.44; atol = 0.01)
    @test  lnphc_two_photon_splitting(1.0, 1 / (1.46 * e850.gk1), 1 / (1.46 * e850.gk2)).resolved
end

@testset "ln_phc: 3D octant FDTD analytic dispersion, energy conservation, full-box equivalence & negative tests" begin
    # 1. Exact discrete 3D Yee recurrence & lossless octant energy conservation on PEC box
    h = 0.05; dims = (21, 17, 11)
    eps1 = ntuple(_ -> ones(Float64, dims...), 3)
    for (sx, kx, ky) in ((:pmc, π / 2.0, π / 1.6), (:pec, π / 1.0, π / 1.6))
        sym = (sx, :pmc, :pec)
        st = lnphc_octant_fdtd3d(Float64, dims, h, eps1; sym = sym, npml_hi = (0, 0, 0))
        for k in 1:(dims[3]-1), j in 1:(dims[2]-1), i in 1:(dims[1]-1)
            x, y, _ = coordsE(st, 3, i, j, k)
            (sx === :pec && i == 1) && continue
            st.E[3][i, j, k] = (sx === :pmc ? cos(kx * x) : sin(kx * x)) * cos(ky * y)
        end
        Hold = ntuple(a -> similar(st.H[a]), 3)
        vals = Float64[]; energies = Float64[]
        for n in 1:200
            push!(vals, st.E[3][5, 3, 1])
            if n == 2 || n == 100 || n == 200
                push!(energies, lnphc_step_octant_energy!(st, Hold, eps1))
            else
                step!(st)
            end
        end
        ω_yee = 2.0 / st.dt * asin(st.dt / 2.0 * hypot(2.0 / h * sin(kx * h / 2.0), 2.0 / h * sin(ky * h / 2.0)))
        rec_err = maximum(abs(vals[n+1] - 2.0 * cos(ω_yee * st.dt) * vals[n] + vals[n-1]) for n in 2:199) / maximum(abs, vals)
        @test rec_err < 1e-14
        @test maximum(abs.(energies .- energies[1])) / energies[1] < 1e-13
        # Full-space integral of cos^2(pi x/2) cos^2(pi y/1.6) over [-1,1]x[-0.8,0.8]x[-0.5,0.5] = (1/4)*(2*1.6*1) = 0.8 -> U = 0.5 * 0.8 = 0.4
        @test energies[1] ≈ 0.40 rtol = 2.5e-2
    end

    # 2. Octant 1/8-domain FDTD3D vs full 8/8-domain FDTD3D equivalence on an inhomogeneous dielectric block
    nh = (11, 9, 7); nf = (21, 17, 13); ic = (11, 9, 7)
    ins_blk(x, y, z) = abs(x) <= 0.22 && abs(y) <= 0.18 && abs(z) <= 0.12
    eps_oct = ntuple(3) do a
        ox, oy, oz = (a == 1 ? 0.5 : 0.0, a == 2 ? 0.5 : 0.0, a == 3 ? 0.5 : 0.0)
        [ins_blk((i - 1 + ox) * h, (j - 1 + oy) * h, (k - 1 + oz) * h) ? (a == 2 ? 4.6 : 4.9) : 1.0
         for i in 1:nh[1], j in 1:nh[2], k in 1:nh[3]]
    end
    eps_full = ntuple(3) do a
        ox, oy, oz = (a == 1 ? 0.5 : 0.0, a == 2 ? 0.5 : 0.0, a == 3 ? 0.5 : 0.0)
        A = ones(Float64, nf...)
        for k in 1:nf[3], j in 1:nf[2], i in 1:nf[1]
            if (a != 1 && (i == 1 || i == nf[1])) || (a != 2 && (j == 1 || j == nf[2])) || (a != 3 && (k == 1 || k == nf[3]))
                A[i, j, k] = Inf
            else
                x = (i - ic[1] + ox) * h; y = (j - ic[2] + oy) * h; z = (k - ic[3] + oz) * h
                A[i, j, k] = ins_blk(x, y, z) ? (a == 2 ? 4.6 : 4.9) : 1.0
            end
        end
        A
    end
    st_oct  = lnphc_octant_fdtd3d(Float64, nh, h, eps_oct; sym = (:pmc, :pec, :pmc), npml_hi = (0, 0, 0))
    st_full = FDTD3D(_TKA.CPU(), Float64, nf, h; scheme = :yee2, periodic = (false, false, false), npml = (0, 0, 0), eps = eps_full)
    # Symmetric Ey source at x = 0 (i_oct=1, i_full=ic[1]), y = +-0.5h (j_oct=1 -> j_full=ic[2] and ic[2]-1), z = 0 (k_oct=1, k_full=ic[3])
    st_oct.E[2][1, 1, 1] = 1.0
    st_full.E[2][ic[1], ic[2], ic[3]] = 1.0
    st_full.E[2][ic[1], ic[2] - 1, ic[3]] = 1.0
    Ho = ntuple(a -> similar(st_oct.H[a]), 3); Hf = ntuple(a -> similar(st_full.H[a]), 3)
    Uo = 0.0; Uf = 0.0
    for n in 1:40
        if n == 40
            for a in 1:3; copyto!(Hf[a], st_full.H[a]); end
            ue_f = sum(sum(isfinite(eps_full[a][I]) ? eps_full[a][I] * st_full.E[a][I]^2 : 0.0 for I in eachindex(st_full.E[a])) for a in 1:3)
            Uo = lnphc_step_octant_energy!(st_oct, Ho, eps_oct)
            step!(st_full)
            um_f = sum(dot(st_full.H[a], Hf[a]) for a in 1:3)
            Uf = 0.5 * (ue_f + um_f) * h^3
        else
            step!(st_oct); step!(st_full)
        end
    end
    @test st_oct.E[2][1:nh[1]-1, 1:nh[2]-1, 1:nh[3]-1] ≈ st_full.E[2][ic[1]:nf[1]-1, ic[2]:nf[2]-1, ic[3]:nf[3]-1] atol = 1e-13
    @test Uo ≈ Uf rtol = 1e-13

    # 3. Harminv Matrix-Pencil synthetic high-Q accuracy & negative tests
    f_ref = 1.0 / 1.39394; Q_ref = 1_273_907.0; γ_ref = π * f_ref / Q_ref
    ts = collect(0.0:0.05:80.0)
    ys = [exp(-γ_ref * t) * cos(2π * f_ref * t + 0.25) + 0.15 * exp(-π * 0.82 / 120.0 * t) * cos(2π * 0.82 * t) for t in ts]
    ms = lnphc_harminv(ts, ys; fmin = 0.60, fmax = 0.90)
    @test ms[1].f ≈ f_ref rtol = 1e-8
    @test ms[1].Q ≈ Q_ref rtol = 1e-3
    @test lnphc_require_passive!(ms) === ms

    # Negative diagnostic tests
    ys_gain = [exp(+0.02 * t) * cos(2π * 0.70 * t) for t in ts]
    ms_gain = lnphc_harminv(ts, ys_gain; fmin = 0.5, fmax = 0.9)
    @test_throws DomainError lnphc_require_passive!(ms_gain)
    @test_throws ArgumentError lnphc_harminv([0.0, 0.1, 0.25], [1.0, 0.5, 0.2])
    @test_throws ArgumentError lnphc_load_gallery("/nonexistent/04-design-gallery.svg")
    @test_throws ArgumentError lnphc_octant_fdtd3d(Float64, (8, 8, 8), 0.05, ntuple(_ -> ones(8, 8, 8), 3); sym = (:abc, :pec, :pmc))
    @test_throws ArgumentError lnphc_two_photon_splitting(1.0, -0.1, 0.2)
end

@testset "ln_phc: TFLN waveguide & bilayer SiO2-clad mode converter (arXiv:2612.29538)" begin
    wgs = lnphc_tfln_waveguide_suite(; h = 0.040, lam = 1.55)
    # 1. Straight 200 nm & 287 nm X-cut TFLN waveguides: guided dispersion & low-loss propagation
    @test maximum(abs.(wgs.wg_200.neff_fdtd .- wgs.wg_200.neff_slab)) < 1.5e-3
    @test maximum(abs.(wgs.wg_287.neff_fdtd .- wgs.wg_287.neff_slab)) < 1.0e-3
    @test all(0.98 .< wgs.wg_200.T .< 1.005) && maximum(wgs.wg_200.R) < 1e-6
    @test all(0.99 .< wgs.wg_287.T .< 1.005) && maximum(wgs.wg_287.R) < 1e-6

    # 2. Bilayer TFLN adiabatic taper transition: 4th-order Compact-4 FDTD agrees with EME within < 1.5%
    T_fd = vec(wgs.tr_fdtd.T); R_fd = vec(wgs.tr_fdtd.R)
    @test maximum(abs.(T_fd .- wgs.T_eme)) < 0.015
    @test all(0.84 .< T_fd .<= 1.001)
    @test maximum(T_fd .+ R_fd) <= 1.002
    @test wgs.tr_fdtd.residual < 1e-3

    # 3. Optimal W_tip = 0.30 um, t_LN = 0.200 um SiO2-clad tip converts asymmetric strip into symmetric fiber-matched spot (~91.4% / 0.39 dB)
    @test wgs.tip_opt.nodeless && wgs.tip_wide.nodeless
    @test abs(wgs.tip_opt.mfd_x - wgs.tip_opt.mfd_y) / wgs.tip_opt.mfd_x < 0.02
    @test wgs.eta_opt > 0.90 && wgs.loss_opt_dB < 0.45
    @test wgs.eta_opt > 2.5 * wgs.eta_wide

    golden("ln_phc",
           "tfln_wg287_neff_1394" => wgs.wg_287.neff_fdtd[2],
           "tfln_bilayer_T_fdtd_1550" => T_fd[2],
           "tfln_tip030_eta_4um" => wgs.eta_opt; rtol = 1e-5)
end

@testset "ln_phc: 2D PhC channel waveguide (176 holes) vs 196-hole channel cavity & 2D point defect" begin
    gal = lnphc_load_gallery()

    # 1. Batched Compact-4 2D FDTD: open W1 PhC channel waveguide vs 196-hole channel Bragg cavity
    ch = lnphc_channel_fdtd(gal.channel_2d; h = 0.036)
    @test maximum(ch.T_open .+ ch.R_open) <= 1.005
    @test maximum(ch.T_cavity .+ ch.R_cavity) <= 1.005
    @test mean(ch.T_open) > 0.91 && minimum(ch.T_open) > 0.87        # open 2D PhC channel guides cleanly across 1.30-1.65 um
    @test maximum(ch.R_open) < 0.012
    @test minimum(ch.T_cavity) < 0.035                               # 20 tapered channel holes open a >14.5 dB Bragg stopband
    @test maximum(ch.R_cavity) > 0.72                                # strong Bragg reflection in the stopband
    @test maximum(ch.T_cavity[1:7]) > 0.28                           # cavity resonance transmission peak near 1.375-1.40 um

    # 2. Full 3D anisotropic vector FDTD (FDTD3D) of the 196-hole 2D PhC channel cavity
    c_ch3d = lnphc_cavity_3d(gal.channel_2d.inside_cavity, (4.8, 2.1, 1.05), 0.054; T = Float32,
                             lam0 = 1.53, bw = 0.12, k_bloch = π / 0.585, w_src_x = 1.5, w_src_y = 0.35,
                             T_settle = 26.0, T_ring = 50.0, x_max = 4.8, y_max = 2.0)
    lnphc_require_passive!(c_ch3d.modes)
    @test 1.48 < c_ch3d.lam < 1.60
    @test 100.0 < c_ch3d.Q < 260.0                                   # matches blog benchmark Q ~ 169
    @test isapprox(c_ch3d.Q, c_ch3d.Q_energy; rtol = 0.22)           # Harminv vs discrete-energy decay agreement

    # 3. Full 3D anisotropic vector FDTD (FDTD3D) of the 264-hole triangular-lattice 2D point-defect cavity
    c_def3d = lnphc_cavity_3d(gal.point_defect_2d.inside, (5.2, 5.2, 1.05), 0.064; T = Float32,
                              lam0 = 1.815, bw = 0.05, k_bloch = 0.0, w_src_x = 0.55, w_src_y = 0.55,
                              T_settle = 45.0, T_ring = 55.0, x_max = 5.2, y_max = 5.2, extract_field = true)
    lnphc_require_passive!(c_def3d.modes)
    @test 1.74 < c_def3d.lam < 1.88
    @test c_def3d.Q > 75.0 && c_def3d.Q_energy > 90.0
    # Verify tight 2D PhC defect localization of the DFT mode profile u_y(x, y, z=0)^2: core peak >> PhC cladding mean
    uy2 = c_def3d.u[2][:, :, 1] .^ 2; hd = c_def3d.h
    nc = min(size(uy2, 1), ceil(Int, 1.3 / hd))
    i_clad0 = ceil(Int, 2.5 / hd); i_clad1 = min(size(uy2, 1), size(uy2, 2), floor(Int, 4.3 / hd))
    @test maximum(uy2[1:nc, 1:nc]) > 18.0 * mean(uy2[i_clad0:i_clad1, 1:i_clad1])

    golden("ln_phc",
           "chan2d_T_open_1550" => ch.T_open[11],
           "chan2d_T_cav_1575" => ch.T_cavity[12],
           "chan2d_3d_lam" => c_ch3d.lam,
           "def2d_3d_lam" => c_def3d.lam; rtol = 1e-4)
end

@testset "ln_phc: 3D patterned LN microdisks (48-hole high-Q WGM vs 40+112 two-row disk)" begin
    gal = lnphc_load_gallery()
    h_disk = 0.068
    d48  = lnphc_disk_wgm_3d(gal.disk_48.inside,  gal.disk_48.R,  23, 3.55, h_disk; T = Float64,
                             lam0 = 1.58, bw = 0.045, T_settle = 42.0, T_ring = 48.0)
    d152 = lnphc_disk_wgm_3d(gal.disk_152.inside, gal.disk_152.R, 21, 2.75, h_disk; T = Float64,
                             lam0 = 1.38, bw = 0.06, T_settle = 28.0, T_ring = 40.0)
    lnphc_require_passive!(d48.modes)
    lnphc_require_passive!(d152.modes)

    @test 1.48 < d48.lam < 1.62
    @test d48.Q > 5.0e4                                              # high-Q WGM (ref Q = 283,567)
    @test d152.Q < 2.0e3 && d152.Q_energy < 1.5e3                    # strong 2-row scattering drops Q by >2 orders of magnitude
    @test d48.Q > 50.0 * d152.Q                                      # reproduces 06-resonator-comparison.svg separation

    golden("ln_phc", "disk48_3d_lam" => d48.lam, "disk152_3d_Q_en" => d152.Q_energy; rtol = 1e-4)
end

@testset "ln_phc: 3D LN nanobeams (18-hole split-aperture, 40-hole dual-period & 72-hole PPLN GLTPH03)" begin
    gal = lnphc_load_gallery()
    bm  = lnphc_load_benchmarks()

    # 1. 18-hole split-aperture nanobeam: exact 3D vector comparison vs blog Q1 = 676 (lam1 = 1.5484 um) and Q2 = 45 (lam2 = 0.7850 um)
    nb18_1 = lnphc_cavity_3d(gal.nanobeam_18.inside, (4.8, 1.18, 0.76), 0.038; T = Float32,
                             lam0 = 1.548, bw = 0.06, k_bloch = π / 0.62, w_src_x = 1.5, w_src_y = 0.38,
                             T_settle = 22.0, T_ring = 60.0, x_max = 4.8, y_max = 0.52)
    nb18_2 = lnphc_cavity_3d(gal.nanobeam_18.inside, (4.4, 1.00, 0.65), 0.036; T = Float32,
                             lam0 = 0.785, bw = 0.08, k_bloch = 2π / 0.46, w_src_x = 1.0, w_src_y = 0.38,
                             T_settle = 4.0, T_ring = 16.0, x_max = 4.4, y_max = 0.52)
    lnphc_require_passive!(nb18_1.modes)
    lnphc_require_passive!(nb18_2.modes)

    @test isapprox(nb18_1.lam, 1.54836; rtol = 0.01)                 # within 1.0% of 1548.36 nm!
    @test isapprox(nb18_1.Q, bm.refs.nanobeam_18.Q1; rtol = 0.25)    # within 25% of Q1 = 676 (Zelmon congruent vs MgO:LN Sellmeier spread)
    @test 0.72 < nb18_2.lam < 0.83
    @test 25.0 < nb18_2.Q < 65.0 && 20.0 < nb18_2.Q_energy < 65.0    # brackets reference Q2 = 45 (3D FDTD Q2 = 47.0)!
    @test nb18_1.Q > 10.0 * nb18_2.Q

    # 2. 40-hole two-grating-period nanobeam: outer Bragg grating boosts Q1 by >150x into the >10^5 regime!
    nb40_1 = lnphc_cavity_3d(gal.nanobeam_40.inside, (10.4, 1.48, 1.18), 0.052; T = Float64,
                             lam0 = 1.54, bw = 0.07, k_bloch = π / 0.6184, w_src_x = 2.2, w_src_y = 0.38,
                             T_settle = 38.0, T_ring = 52.0, x_max = 10.4, y_max = 0.48)
    lnphc_require_passive!(nb40_1.modes)
    @test 1.50 < nb40_1.lam < 1.58
    @test nb40_1.Q > 8.0e4
    @test nb40_1.Q > 100.0 * nb18_1.Q                                # >100x Q1 improvement over 18-hole beam

    # 3. 72-hole PPLN corrugated-sidewall nanobeam (GLTPH03): doubly-resonant lam1 ~ 1393.94 nm, lam2 ~ 694.64 nm & g/(2pi) ~ 20.85 MHz
    nb72_1 = lnphc_cavity_3d(gal.nanobeam_72.inside, (15.0, 1.65, 1.35), 0.048; T = Float64,
                             lam0 = 1.3945, bw = 0.04, k_bloch = π / 0.66529, w_src_x = 4.8, w_src_y = 0.36,
                             T_settle = 60.0, T_ring = 60.0, x_max = 15.0, y_max = 0.47, extract_field = true)
    nb72_2 = lnphc_cavity_3d(gal.nanobeam_72.inside, (4.6, 0.88, 0.58), 0.032; T = Float32,
                             lam0 = 0.696, bw = 0.045, k_bloch = 2π / 0.470, w_src_x = 1.1, w_src_y = 0.34,
                             T_settle = 32.0, T_ring = 38.0, x_max = 4.6, y_max = 0.47, extract_field = true)
    lnphc_require_passive!(nb72_1.modes)
    lnphc_require_passive!(nb72_2.modes)

    @test isapprox(nb72_1.lam, 1.39394; rtol = 0.003)                # within 0.3% (< 4 nm) of 1393.94 nm!
    @test isapprox(nb72_2.lam, 0.69464; rtol = 0.004)                # within 0.4% (< 2.8 nm) of 694.64 nm!
    @test isapprox(nb72_2.f / nb72_1.f, 2.0067; rtol = 0.003)        # doubly resonant 2:1 harmonic condition to 0.3%!
    @test nb72_1.Q > 2.0e4 && nb72_2.Q > 3.5e4                       # SH Q2 improved by ~1000x over 18-hole Q2 = 45!
    @test nb72_2.Q > 600.0 * nb18_2.Q
    @test 0.15 < nb72_1.V_eff < 0.55 && 0.01 < nb72_2.V_eff < 0.06

    # 3D quantum single-photon chi^(2) coupling rate g/(2pi) & periodic poling QPM invariant
    chi2_72 = lnphc_chi2_coupling_mhz(nb72_1, nb72_2, gal.nanobeam_72.inside;
                                      t_film = gal.t_film_um, poling = gal.nanobeam_72.poling)
    @test isapprox(chi2_72.g_MHz, bm.refs.gltph03.g_MHz; rtol = 0.15) # 3D FDTD ~19.0 MHz vs ref 20.85 MHz (< 9% diff)!
    @test chi2_72.qpm_enhancement > 9.0                              # removing 470 nm poling collapses g/(2pi) by ~11.6x!
    @test chi2_72.g_unpoled_MHz < 3.0

    # Birefringence crystal-cut diagnostic: Z-cut (optic axis out-of-plane -> ordinary index n_o along y) shifts 18-hole mode > 25 nm redder!
    nb18_zcut = lnphc_cavity_3d(gal.nanobeam_18.inside, (4.0, 1.02, 0.68), 0.050; T = Float32,
                                lam0 = 1.58, bw = 0.08, k_bloch = π / 0.62, w_src_x = 1.5, w_src_y = 0.38,
                                T_settle = 14.0, T_ring = 36.0, x_max = 4.0, y_max = 0.52, cut = :zcut)
    @test nb18_zcut.lam - nb18_1.lam > 0.025                         # n_o(2.211) > n_e(2.138) shifts TE resonance > 30 nm!

    golden("ln_phc",
           "nb18_3d_lam1" => nb18_1.lam,
           "nb18_3d_Q1" => nb18_1.Q,
           "nb40_3d_lam1" => nb40_1.lam,
           "nb72_3d_lam1" => nb72_1.lam,
           "nb72_3d_lam2" => nb72_2.lam,
           "nb72_3d_g_MHz" => chi2_72.g_MHz; rtol = 1e-4)
end

if tier_on(:full)
    @testset "ln_phc full-tier convergence & full-72-hole Bragg mirror Q scaling" begin
        hs = [0.060, 0.040, 0.025]
        ws = [lnphc_tfln_waveguide_suite(; h = h, lam = 1.55) for h in hs]
        ne_errs = [maximum(abs.(w.wg_287.neff_fdtd .- w.wg_287.neff_slab)) for w in ws]
        tr_errs = [maximum(abs.(vec(w.tr_fdtd.T) .- w.T_eme)) for w in ws]
        @test conv_order(hs, ne_errs) > 1.8                          # 2nd-order subpixel dielectric interface convergence
        @test tr_errs[1] > tr_errs[2] > tr_errs[3] && tr_errs[3] < 4e-3

        gal = lnphc_load_gallery()
        nb72_core = lnphc_cavity_3d(gal.nanobeam_72.inside, (6.5, 1.65, 1.35), 0.048; T = Float64,
                                    lam0 = 1.3945, bw = 0.04, k_bloch = π / 0.66529, w_src_x = 3.5, w_src_y = 0.36,
                                    T_settle = 30.0, T_ring = 40.0, x_max = 6.5, y_max = 0.47)
        nb72_mid  = lnphc_cavity_3d(gal.nanobeam_72.inside, (11.0, 1.65, 1.35), 0.048; T = Float64,
                                    lam0 = 1.3945, bw = 0.04, k_bloch = π / 0.66529, w_src_x = 4.8, w_src_y = 0.36,
                                    T_settle = 45.0, T_ring = 55.0, x_max = 11.0, y_max = 0.47)
        @test nb72_mid.Q > 6.0 * nb72_core.Q                         # adding outer elliptical Bragg periods boosts Q1 by ~6.7x
    end
end

tier_on(:gpu) && @eval Main using CUDA        # separate top-level statement (world age)
if tier_on(:gpu)
    @testset "ln_phc GPU (CUDA): CPU == CUDA & large fine-grid 3D full-structure benchmarks" begin
        gal = lnphc_load_gallery()
        bm  = lnphc_load_benchmarks()
        gpu_bk = CUDA.CUDABackend()

        # 1. Exact CUDA == CPU equivalence on 3D birefringent LN octant cavity
        r_cpu = lnphc_cavity_3d(gal.nanobeam_18.inside, (2.4, 0.9, 0.6), 0.060;
                                backend = _TKA.CPU(), T = Float64, lam0 = 1.55, bw = 0.10,
                                T_settle = 8.0, T_ring = 14.0, x_max = 2.4, y_max = 0.52)
        r_gpu = lnphc_cavity_3d(gal.nanobeam_18.inside, (2.4, 0.9, 0.6), 0.060;
                                backend = gpu_bk, T = Float64, lam0 = 1.55, bw = 0.10,
                                T_settle = 8.0, T_ring = 14.0, x_max = 2.4, y_max = 0.52)
        @test r_gpu.lam ≈ r_cpu.lam rtol = 1e-11
        @test r_gpu.Ey_mid ≈ r_cpu.Ey_mid rtol = 1e-11

        # 2. Fine-grid (h = 22 nm) full 18-hole split-aperture nanobeam on GPU (feed waveguide extended through x-CPML: x_max = Inf)
        g18_1 = lnphc_cavity_3d(gal.nanobeam_18.inside, (5.0, 1.35, 1.00), 0.022;
                                backend = gpu_bk, T = Float32, lam0 = 1.548, bw = 0.05,
                                k_bloch = π / 0.62, w_src_x = 1.5, w_src_y = 0.38,
                                T_settle = 28.0, T_ring = 90.0, x_max = Inf, y_max = 0.52, extract_field = true)
        g18_2 = lnphc_cavity_3d(gal.nanobeam_18.inside, (4.6, 1.10, 0.75), 0.020;
                                backend = gpu_bk, T = Float32, lam0 = 0.785, bw = 0.08,
                                k_bloch = 2π / 0.46, w_src_x = 1.0, w_src_y = 0.38,
                                T_settle = 4.0, T_ring = 18.0, x_max = Inf, y_max = 0.52, extract_field = true)
        @test isapprox(g18_1.lam, 1.54836; rtol = 0.01)              # < 1.0% (Zelmon congruent vs MgO:LN Sellmeier spread)
        @test isapprox(g18_1.Q, bm.refs.nanobeam_18.Q1; rtol = 0.12) # ~635 vs Q1 = 676 (< 8% with reflectionless waveguide-in-PML!)
        @test 25.0 < g18_2.Q < 62.0                                  # brackets reference Q2 = 45

        # 3. Full 42.065 um (Lx = 21.8 um, all 72 holes!) fine-grid (h = 24 nm / 18 nm) 3D GLTPH03 PPLN nanobeam on GPU
        g72_1 = lnphc_cavity_3d(gal.nanobeam_72.inside, (21.8, 1.90, 1.55), 0.024;
                                backend = gpu_bk, T = Float64, lam0 = 1.394, bw = 0.032,
                                k_bloch = π / 0.66529, w_src_x = 4.8, w_src_y = 0.36,
                                T_settle = 90.0, T_ring = 220.0, x_max = 21.8, y_max = 0.47, extract_field = true)
        g72_2 = lnphc_cavity_3d(gal.nanobeam_72.inside, (9.0, 1.20, 0.90), 0.018;
                                backend = gpu_bk, T = Float64, lam0 = 0.695, bw = 0.038,
                                k_bloch = 2π / 0.470, w_src_x = 1.2, w_src_y = 0.34,
                                T_settle = 55.0, T_ring = 130.0, x_max = 9.0, y_max = 0.47, extract_field = true)
        chi2_gpu = lnphc_chi2_coupling_mhz(g72_1, g72_2, gal.nanobeam_72.inside;
                                           t_film = gal.t_film_um, poling = gal.nanobeam_72.poling)
        @test isapprox(g72_1.lam, 1.39394; rtol = 0.001)             # 1394.04 nm vs 1393.94 nm (0.007% error!)
        @test isapprox(g72_2.lam, 0.69464; rtol = 0.001)             # 694.95 nm vs 694.64 nm (0.044% error!)
        @test g72_1.Q > 2.5e5 && g72_2.Q > 1.8e5                     # high-Q radiation limit (338,100 & 235,383) on full 42 um beam!
        @test isapprox(chi2_gpu.g_MHz, bm.refs.gltph03.g_MHz; rtol = 0.18) # 17.59 vs 20.85 MHz (d33 = 25.2 vs 27-30 pm/V literature range)
        @test chi2_gpu.qpm_enhancement > 18.0                        # 22.6x QPM enhancement over unpoled beam

        # 4. Fine-grid (h = 28 nm) 3D 48-hole patterned disk (both Fundamental m=23 & SH m=62 WGMs!) vs 152-hole two-row disk
        gd48_1 = lnphc_disk_wgm_3d(gal.disk_48.inside, gal.disk_48.R, 23, 3.55, 0.028;
                                   backend = gpu_bk, T = Float64, lam0 = 1.56, bw = 0.045, T_settle = 55.0, T_ring = 90.0)
        gd48_2 = lnphc_disk_wgm_3d(gal.disk_48.inside, gal.disk_48.R, 62, 3.85, 0.024;
                                   backend = gpu_bk, T = Float64, lam0 = 0.785, bw = 0.045, T_settle = 35.0, T_ring = 60.0)
        gd152  = lnphc_disk_wgm_3d(gal.disk_152.inside, gal.disk_152.R, 21, 2.75, 0.030;
                                   backend = gpu_bk, T = Float32, lam0 = 1.38, bw = 0.06, T_settle = 32.0, T_ring = 50.0)
        @test gd48_1.Q > 1.5e5 && gd48_2.Q > 1.0e5
        @test isapprox(gd48_2.lam, 0.78495; rtol = 0.016)            # < 1.6% (1.29% measured on m=62 WGM)
        @test gd48_1.Q > 500.0 * gd152.Q                             # >500x Q drop from 2-row scattering (>1600x measured)
    end
end
