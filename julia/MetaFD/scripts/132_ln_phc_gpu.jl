# High-resolution 3D vector FDTD benchmark & validation of all downloaded Lithium Niobate
# photonic-crystal cavities, patterned microdisks, 2D PhC channels, and nanobeams from
# https://quantum-noise.ghost.io/ai-ate-simulation-software/ on CUDA GPU (spark-bc08.local, GB10).
#
# Usage on spark-bc08.local:
#   flock /tmp/metafd_gpu.lock ./scripts/guard.sh 25 julia -t 8 --project=. scripts/132_ln_phc_gpu.jl gpu

ENV["GKSwstype"] = "100"
using MetaFD, Printf, LinearAlgebra, Statistics
import KernelAbstractions as KA

const SRC132 = joinpath(@__DIR__, "..", "src")
for f in ("fdtd2d_te", "pic2d", "pic_trans", "fdtd3d", "ln_phc")
    include(joinpath(SRC132, f * ".jl"))
end

const USE_GPU = "gpu" in ARGS
USE_GPU && @eval using CUDA
get_backend() = USE_GPU ? Base.invokelatest(() -> CUDA.CUDABackend()) : KA.CPU()

function main()
    bk = get_backend()
    dev_str = USE_GPU ? Base.invokelatest(() -> CUDA.name(CUDA.device())) : "CPU ($(Threads.nthreads()) threads)"
    @printf("=== MetaFD 3D Vector FDTD — Lithium Niobate Photonic Crystal Benchmark Suite ===\n")
    @printf("Backend: %s (%s)\n\n", nameof(typeof(bk)), dev_str)
    flush(stdout)

    gal = lnphc_load_gallery()
    bm  = lnphc_load_benchmarks()

    # 1. TFLN Waveguide & Bilayer SiO2-Clad Mode Converter (fine h = 25 nm)
    t0 = time()
    wgs = lnphc_tfln_waveguide_suite(; h = 0.025, lam = 1.55)
    @printf("[1] TFLN Waveguide & Bilayer Mode Converter (h = 25 nm, %.1f s):\n", time() - t0)
    @printf("    200 nm TFLN max |neff_fdtd - neff_slab| = %.2e, T = %.4f\n",
            maximum(abs.(wgs.wg_200.neff_fdtd .- wgs.wg_200.neff_slab)), wgs.wg_200.T[2])
    @printf("    287 nm TFLN max |neff_fdtd - neff_slab| = %.2e, T = %.4f\n",
            maximum(abs.(wgs.wg_287.neff_fdtd .- wgs.wg_287.neff_slab)), wgs.wg_287.T[2])
    @printf("    Bilayer transition (1.55 um): T_FDTD = %.4f vs T_EME = %.4f (diff = %.4f)\n",
            wgs.tr_fdtd.T[2, 1], wgs.T_eme[2], abs(wgs.tr_fdtd.T[2, 1] - wgs.T_eme[2]))
    @printf("    W_tip = 0.30 um facet overlap (4.0 um MFD fiber): %.2f%% (%.3f dB; Qi et al. ref 91%% / 0.4 dB)\n\n",
            100 * wgs.eta_opt, wgs.loss_opt_dB)
    flush(stdout)

    # 2. 2D PhC Channel Waveguide (176 holes) vs 196-Hole Channel Cavity (fine h = 25 nm Compact-4 + h = 26 nm 3D FDTD)
    t0 = time()
    ch2d = lnphc_channel_fdtd(gal.channel_2d; h = 0.025)
    ch3d = lnphc_cavity_3d(gal.channel_2d.inside_cavity, (5.0, 2.2, 1.25), 0.026;
                           backend = bk, T = Float32, lam0 = 1.54, bw = 0.10,
                           k_bloch = π / 0.585, w_src_x = 1.5, w_src_y = 0.35,
                           T_settle = 32.0, T_ring = 70.0, x_max = 5.0, y_max = 2.0)
    @printf("[2] Channel in 2D LN Photonic Crystal (196 holes, %.1f s):\n", time() - t0)
    @printf("    Open W1 channel (176 holes, h = 25 nm Compact-4): mean T = %.4f, max R = %.4f\n",
            mean(ch2d.T_open), maximum(ch2d.R_open))
    @printf("    196-hole channel cavity (h = 25 nm Compact-4): stopband min T = %.4f, max R = %.4f\n",
            minimum(ch2d.T_cavity), maximum(ch2d.R_cavity))
    @printf("    3D FDTD channel cavity (h = 26 nm, grid %s): lam = %.2f nm, Q_harminv = %.1f, Q_energy = %.1f (blog ref Q ~ 169)\n\n",
            string(ch3d.dims), ch3d.lam * 1e3, ch3d.Q, ch3d.Q_energy)
    flush(stdout)

    # 3. 2D Triangular-Lattice Point-Defect Cavity (264 holes, fine h = 30 nm 3D FDTD)
    t0 = time()
    def3d = lnphc_cavity_3d(gal.point_defect_2d.inside, (5.6, 5.6, 1.20), 0.030;
                            backend = bk, T = Float32, lam0 = 1.815, bw = 0.05,
                            k_bloch = 0.0, w_src_x = 0.55, w_src_y = 0.55,
                            T_settle = 48.0, T_ring = 65.0, x_max = 5.6, y_max = 5.6, extract_field = true)
    @printf("[3] 2D Point Defect in Triangular LN Lattice (264 holes, h = 30 nm, grid %s, %.1f s):\n",
            string(def3d.dims), time() - t0)
    @printf("    lam = %.2f nm, Q_harminv = %.1f, Q_energy = %.1f, V_eff = %.3f um^3\n\n",
            def3d.lam * 1e3, def3d.Q, def3d.Q_energy, def3d.V_eff)
    flush(stdout)

    # 4. Patterned Microdisks: 48-Hole Disk vs 40 + 112 Two-Row Disk (fine h = 28 nm / 24 nm 3D FDTD)
    t0 = time()
    d48_1 = lnphc_disk_wgm_3d(gal.disk_48.inside, gal.disk_48.R, 23, 3.55, 0.028;
                              backend = bk, T = Float64, lam0 = 1.56, bw = 0.045, T_settle = 55.0, T_ring = 95.0)
    d48_2 = lnphc_disk_wgm_3d(gal.disk_48.inside, gal.disk_48.R, 62, 3.85, 0.024;
                              backend = bk, T = Float64, lam0 = 0.785, bw = 0.045, T_settle = 35.0, T_ring = 65.0)
    d152  = lnphc_disk_wgm_3d(gal.disk_152.inside, gal.disk_152.R, 21, 2.75, 0.030;
                              backend = bk, T = Float32, lam0 = 1.38, bw = 0.06, T_settle = 32.0, T_ring = 50.0)
    @printf("[4] Patterned LN Microdisks (%.1f s):\n", time() - t0)
    @printf("    48-hole disk Fund (m=23, h=28 nm, grid %s): lam = %.2f nm (ref 1550.25 nm), Q = %.0f (ref 283,567)\n",
            string(d48_1.dims), d48_1.lam * 1e3, d48_1.Q)
    @printf("    48-hole disk SH   (m=62, h=24 nm, grid %s): lam = %.2f nm (ref  784.95 nm), Q = %.0f (ref 294,157)\n",
            string(d48_2.dims), d48_2.lam * 1e3, d48_2.Q)
    @printf("    40+112 two-row disk (m=21, h=30 nm, grid %s): lam = %.2f nm, Q = %.1f, Q_energy = %.1f\n\n",
            string(d152.dims), d152.lam * 1e3, d152.Q, d152.Q_energy)
    flush(stdout)

    # 5. 18-Hole Split-Aperture Nanobeam (fine h = 20 nm / 18 nm 3D FDTD; feed waveguide extended through x-CPML)
    t0 = time()
    nb18_1 = lnphc_cavity_3d(gal.nanobeam_18.inside, (5.0, 1.35, 1.00), 0.020;
                             backend = bk, T = Float32, lam0 = 1.548, bw = 0.05,
                             k_bloch = π / 0.62, w_src_x = 1.5, w_src_y = 0.38,
                             T_settle = 28.0, T_ring = 95.0, x_max = Inf, y_max = 0.52, extract_field = true)
    nb18_2 = lnphc_cavity_3d(gal.nanobeam_18.inside, (4.6, 1.10, 0.75), 0.018;
                             backend = bk, T = Float32, lam0 = 0.785, bw = 0.08,
                             k_bloch = 2π / 0.46, w_src_x = 1.0, w_src_y = 0.38,
                             T_settle = 4.0, T_ring = 18.0, x_max = Inf, y_max = 0.52, extract_field = true)
    @printf("[5] 18-Hole Split-Aperture LN Nanobeam (%.1f s):\n", time() - t0)
    @printf("    Fund (h=20 nm, grid %s): lam = %.2f nm (ref 1548.36 nm, err %.2f%%), Q = %.1f (ref 676, err %.2f%%), V = %.3f um^3\n",
            string(nb18_1.dims), nb18_1.lam * 1e3, 100 * abs(nb18_1.lam - 1.54836) / 1.54836,
            nb18_1.Q, 100 * abs(nb18_1.Q - 676) / 676, nb18_1.V_eff)
    @printf("    SH   (h=18 nm, grid %s): lam = %.2f nm (ref  784.95 nm), Q = %.1f (ref 45), Q_energy = %.1f\n\n",
            string(nb18_2.dims), nb18_2.lam * 1e3, nb18_2.Q, nb18_2.Q_energy)
    flush(stdout)

    # 6. 40-Hole Dual-Period Nanobeam (full Lx = 11.4 um, fine h = 24 nm 3D FDTD)
    t0 = time()
    nb40_1 = lnphc_cavity_3d(gal.nanobeam_40.inside, (11.4, 1.75, 1.40), 0.024;
                             backend = bk, T = Float64, lam0 = 1.54, bw = 0.05,
                             k_bloch = π / 0.6184, w_src_x = 2.4, w_src_y = 0.38,
                             T_settle = 60.0, T_ring = 140.0, x_max = 11.4, y_max = 0.48)
    @printf("[6] 40-Hole Two-Grating-Period LN Nanobeam (h = 24 nm, grid %s, %.1f s):\n",
            string(nb40_1.dims), time() - t0)
    @printf("    Fund: lam = %.2f nm, Q = %.0f (%.0fx improvement over 18-hole Q1 = 676)\n\n",
            nb40_1.lam * 1e3, nb40_1.Q, nb40_1.Q / 676.0)
    flush(stdout)

    # 7. Full 42.065 um, 72-Hole PPLN Corrugated-Sidewall Nanobeam GLTPH03 (fine h = 24 nm / 18 nm 3D FDTD)
    t0 = time()
    nb72_1 = lnphc_cavity_3d(gal.nanobeam_72.inside, (21.8, 1.90, 1.55), 0.024;
                             backend = bk, T = Float64, lam0 = 1.394, bw = 0.032,
                             k_bloch = π / 0.66529, w_src_x = 4.8, w_src_y = 0.36,
                             T_settle = 90.0, T_ring = 220.0, x_max = 21.8, y_max = 0.47, extract_field = true)
    nb72_2 = lnphc_cavity_3d(gal.nanobeam_72.inside, (9.0, 1.20, 0.90), 0.018;
                             backend = bk, T = Float64, lam0 = 0.695, bw = 0.038,
                             k_bloch = 2π / 0.470, w_src_x = 1.2, w_src_y = 0.34,
                             T_settle = 55.0, T_ring = 130.0, x_max = 9.0, y_max = 0.47, extract_field = true)
    chi2_72 = lnphc_chi2_coupling_mhz(nb72_1, nb72_2, gal.nanobeam_72.inside;
                                      t_film = gal.t_film_um, poling = gal.nanobeam_72.poling)
    @printf("[7] 72-Hole PPLN Corrugated-Sidewall Nanobeam GLTPH03 (Full 42.065 um, %.1f s):\n", time() - t0)
    @printf("    Fund (h=24 nm, grid %s = %.2fM octant / %.1fM full cells): lam = %.2f nm (ref 1393.94 nm, err %.3f%%), Q = %.0f (ref 1,273,907), V = %.4f um^3\n",
            string(nb72_1.dims), prod(nb72_1.dims) / 1e6, 8 * prod(nb72_1.dims) / 1e6,
            nb72_1.lam * 1e3, 100 * abs(nb72_1.lam - 1.39394) / 1.39394, nb72_1.Q, nb72_1.V_eff)
    @printf("    SH   (h=18 nm, grid %s = %.2fM octant / %.1fM full cells): lam = %.2f nm (ref  694.64 nm, err %.3f%%), Q = %.0f (ref   517,893), V = %.4f um^3\n",
            string(nb72_2.dims), prod(nb72_2.dims) / 1e6, 8 * prod(nb72_2.dims) / 1e6,
            nb72_2.lam * 1e3, 100 * abs(nb72_2.lam - 0.69464) / 0.69464, nb72_2.Q, nb72_2.V_eff)
    @printf("    Harmonic frequency ratio f2 / f1 = %.5f (ref 2.00670)\n", nb72_2.f / nb72_1.f)
    @printf("    Single-photon chi^(2) coupling g / 2pi = %.2f MHz (ref 20.85 MHz, err %.2f%%) | unpoled = %.2f MHz (%.1fx QPM boost)\n",
            chi2_72.g_MHz, 100 * abs(chi2_72.g_MHz - bm.refs.gltph03.g_MHz) / bm.refs.gltph03.g_MHz,
            chi2_72.g_unpoled_MHz, chi2_72.qpm_enhancement)
    flush(stdout)
end

main()
