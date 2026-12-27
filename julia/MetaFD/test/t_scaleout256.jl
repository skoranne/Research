# Unit tests for QPUScaleOut256 (broadband JSA convolution, PNR + g^(2) fault injection,
# FDTD-to-PTM + Sinai-QRNG Pauli twirling, gate-by-gate circuit-level QEC DEM & hook errors,
# inter-block transversal CNOT, 256-logical T-factory budget, and 2D thermal solver invariants).
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "pic_thermal.jl"))
include(joinpath(@__DIR__, "..", "src", "qpu22.jl"))
include(joinpath(@__DIR__, "..", "src", "oneway.jl"))
include(joinpath(@__DIR__, "..", "src", "qpuqec.jl"))
include(joinpath(@__DIR__, "..", "src", "qpu_scaleout256.jl"))
using .QPU22, .OneWay, .QPUQEC, .QPUScaleOut256

@testset "QPUScaleOut256 — Verification & Scale-Out Primitives" begin
    @testset "PNR confusion matrix column-stochastic conservation & limits" begin
        for mdl in (:ideal, :tes_pnr, :pseudo_pnr, :threshold)
            P = pnr_confusion_matrix(mdl; nmax = 6, eta = 0.95, p_dark = 1e-6, eps_pnr = 0.02, M_mux = 8)
            @test size(P) == (7, 7)
            @test all(>=(0.0), P)
            for col in 1:7
                @test sum(P[:, col]) ≈ 1.0 atol = 1e-12
            end
        end
        # Ideal PNR must be exact identity
        @test pnr_confusion_matrix(:ideal; nmax = 5) == Matrix{Float64}(I, 6, 6)
        # Threshold detector at eta=1, p_dark=0 collapses all n>=1 to m=1
        Pt = pnr_confusion_matrix(:threshold; nmax = 4, eta = 1.0, p_dark = 0.0)
        @test Pt[1, 1] ≈ 1.0
        for n in 1:4; @test Pt[2, n + 1] ≈ 1.0; end
        # Pseudo-PNR M=4 for n=2 photons (eta=1, p_dark=0): P(m=2|2)=3/4, P(m=1|2)=1/4!
        Pm4 = pnr_confusion_matrix(:pseudo_pnr; nmax = 4, eta = 1.0, p_dark = 0.0, M_mux = 4)
        @test Pm4[2, 3] ≈ 0.25 atol = 1e-12
        @test Pm4[3, 3] ≈ 0.75 atol = 1e-12
    end

    @testset "Grice PNR + g^(2) exact probability partitioning" begin
        F8 = boosted_link_matrix()
        # Ideal PNR, p_pair=0 -> exact 75% CZ, 25% fail, 0 erasure, 0 unheralded error!
        r_id = grice_pnr_g2_audit(F8, pnr_confusion_matrix(:ideal); p_pair = 0.0)
        @test r_id.p_true_cz ≈ 0.75 atol = 1e-10
        @test r_id.p_true_fail ≈ 0.25 atol = 1e-10
        @test r_id.p_heralded_erasure < 1e-10
        @test r_id.unheralded_err_given_cz < 1e-12
        # Threshold detector collapses Grice p_true_cz severely (most of 218 patterns have >=2 photons on one port!)
        r_th = grice_pnr_g2_audit(F8, pnr_confusion_matrix(:threshold; eta = 1.0, p_dark = 0.0); p_pair = 0.0)
        @test r_th.p_true_cz < 0.30
        @test r_th.p_heralded_erasure > 0.50
        # Nonzero g^(2) multi-pair rate creates nonzero unheralded false CZ errors!
        r_g2 = grice_pnr_g2_audit(F8, pnr_confusion_matrix(:tes_pnr; eta = 0.98, eps_pnr = 0.01); p_pair = 0.005)
        @test r_g2.p_unheralded_g2_cz > 0.0
        @test r_g2.unheralded_err_given_cz > r_id.unheralded_err_given_cz
        @test r_g2.p_true_cz + r_g2.p_true_fail + r_g2.p_heralded_erasure + r_g2.p_unheralded_pnr_cz + r_g2.p_unheralded_g2_cz <= 1.01
    end

    @testset "FDTD -> PTM extraction & Sinai-QRNG Pauli twirling quadratic->linear suppression" begin
        # Ideal link tile -> exact identity PTM, zero off-diagonal, zero error!
        p0 = fdtd_link_ptm(OneWay.link_matrix(); boosted = false)
        @test p0.R_ptm ≈ Matrix{Float64}(I, 16, 16) atol = 1e-12
        @test p0.coherent_offdiag_norm < 1e-12
        @test p0.p_err_twirled < 1e-12
        # Internal symmetric phase detuning on B1 is self-twirled across the 4 CZ click outcomes (stochastic Z-dephasing)
        F_int = OneWay.link_matrix(π / 2 + 0.05)
        pi_ = fdtd_link_ptm(F_int; boosted = false)
        @test pi_.coherent_offdiag_norm < 1e-12
        @test pi_.p_err_twirled > 1e-4
        # Input-rail thermal/spiral phase drift (0.05 rad on A1) is NOT self-twirled -> coherent rotation blowing up O(L^2) vs twirling!
        F_bias = OneWay.link_matrix() * Diagonal(ComplexF64[1, cis(0.05), 1, 1])
        pb = fdtd_link_ptm(F_bias; boosted = false)
        @test pb.coherent_offdiag_norm > 0.10
        @test pb.p_err_twirled > 1e-4
        dec = coherent_vs_twirled_decay(pb.R_ptm, [1, 20, 50])
        @test dec[1].infid_coherent ≈ dec[1].infid_twirled atol = 1e-10 # identical at L=1
        @test dec[3].infid_coherent > 10.0 * dec[3].infid_twirled       # quadratic vs linear at L=50!
        # Boosted ideal F8 also gives exact identity PTM!
        pb0 = fdtd_link_ptm(boosted_link_matrix(); boosted = true)
        @test pb0.R_ptm ≈ Matrix{Float64}(I, 16, 16) atol = 1e-10
    end

    @testset "Broadband JSA convolution reproduces single-wavelength fidelity at constant S(lam)" begin
        S0 = OneWay.link_matrix()
        lams = [1.308, 1.310, 1.312]
        # Separable rank-1 Gaussian JSA (exact purity V = 1) with wavelength-independent S0 -> F == 1.0!
        fs = collect(range(-1.0, 1.0; length = 11))
        g1 = [exp(-2.0 * f^2) for f in fs]
        J1 = g1 * transpose(g1)
        rows = broadband_link_audit(lams, [S0, S0, S0], J1, fs, 0.5; filter_fwhm_ratios = [0.5, 1.0])
        @test rows[1].purity_V ≈ 1.0 atol = 1e-10
        @test rows[1].F_disp_only_V1 ≈ 1.0 atol = 1e-10
        @test rows[1].F_broadband_full ≈ 1.0 atol = 1e-10
        # Dispersive tile (phase error growing linearly away from lam0) lowers F_disp_only_V1 strictly below F_center!
        S_disp = [OneWay.link_matrix(π / 2 - 0.12), S0, OneWay.link_matrix(π / 2 + 0.12)]
        rows_d = broadband_link_audit(lams, S_disp, J1, fs, 0.5; filter_fwhm_ratios = [0.25, 1.5])
        @test rows_d[2].F_disp_only_V1 < rows_d[1].F_disp_only_V1 < 1.0
    end

    @testset "Circuit-level DEM hook errors, BP+OSD-2 decoding & inter-block CNOT" begin
        c7 = steane()
        dem = build_circuit_dem(c7, 3; p_2q_local = 1e-3, p_2q_seam = 1e-3, p_idle = 2e-4, p_meas = 1e-3)
        @test dem.n_det == 12 # 3 checks * (T + 1) with final data readout boundary
        @test dem.n_hook_events > 0 # weight>=2 correlated hook errors MUST be present!
        # CRITICAL INVARIANT: NO single circuit fault may produce an undetectable logical flip (empty detectors + nonempty logical)!
        @test all(j -> !isempty(dem.at[j]) || isempty(dem.log_flips[j]), 1:dem.n_edges)
        # Low-error circuit-level QEC on Steane [[7,1,3]] beats unencoded physical error rate
        r_low  = circuit_level_qec_sim(c7; T = 3, N = 300, p_2q_local = 5e-4, p_2q_seam = 5e-4, p_idle = 1e-4, p_meas = 5e-4, osd = 2, seed = 11)
        r_high = circuit_level_qec_sim(c7; T = 3, N = 300, p_2q_local = 2e-2, p_2q_seam = 2e-2, p_idle = 4e-3, p_meas = 2e-2, osd = 2, seed = 11)
        @test r_low.p_fail < 0.05
        @test r_high.p_fail > r_low.p_fail
        # Inter-block transversal logical CNOT monotonicity
        rc_lo = logical_cnot_seam_sim(c7; p_seam = 2e-4, p_local = 5e-4, N = 300, osd = 2, seed = 22)
        rc_hi = logical_cnot_seam_sim(c7; p_seam = 2e-2, p_local = 2e-2, N = 300, osd = 2, seed = 22)
        @test rc_lo.p_fail_cnot < rc_hi.p_fail_cnot
        # 256-logical budget sanity
        bud = scaleout_256_logical_budget()
        @test bud.d6_256logical.logical_q >= 256
        @test bud.d12_256logical.logical_q >= 256
        @test bud.d12_256logical.p_T_out < bud.d6_256logical.p_T_out
    end

    @testset "2D thermal solver: air trenches reduce lateral crosstalk and P_pi" begin
        r_un = thermal_phase_shifter(; w_core = 0.48, t_core = 0.30, t_box = 3.0, t_clad = 1.2, width = 40.0, h = 0.20,
                                     lam = 1.31, dndT = 2.45e-5, k_si = 20.0, c_si = 2.1e6, dt = 1e-6, t_end = 50e-6, x_probe = 10.0)
        r_tr = thermal_phase_shifter(; w_core = 0.48, t_core = 0.30, t_box = 3.0, t_clad = 1.2, width = 40.0, h = 0.20,
                                     lam = 1.31, dndT = 2.45e-5, k_si = 20.0, c_si = 2.1e6, dt = 1e-6, t_end = 50e-6, x_probe = 10.0,
                                     trench_at = 3.0, trench_w = 3.0)
        @test r_tr.P_pi_mW < r_un.P_pi_mW
        @test r_tr.leak < 0.25 * r_un.leak
    end
end
