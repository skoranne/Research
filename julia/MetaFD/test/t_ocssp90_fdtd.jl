# All-nitride redesign of the projective-plane switch, the part that steps in time or solves the heat equation: couplers
# with bends that have no step of curvature, the TM crossing, the quasi-TM wavelength-insensitive coupler, heater trenches.
# (Mode solvers and technology models: t_ocssp90_models.jl.) Goldens from these grids.
addon("fdtd2d_te.jl"); addon("pic2d.jl"); addon("pic_thermal.jl")

@testset "ocssp90: sine bends in a coupler, TM crossing, quasi-TM coupler" begin
    # a short directional coupler runs with either shape and conserves power; the sine bend keeps the guides apart for longer
    c = pic_dc([4.0]; h = 0.04, lams = [1.311], Ls = 6.0); s = pic_dc([4.0]; h = 0.04, lams = [1.311], Ls = 6.0, bend = :sin)
    @test 0.97 < s.bar[1] + s.cross[1] < 1.01 && s.cross[1] != c.cross[1] && s.residual < 1e-3
    golden("ocssp90", "dc_sin_bend_cross" => s.cross[1]; rtol = 1e-5)
    te = pic_interlayer([0.6]; t_bus = 0.5, t_bar = 0.5, h = 0.04, L = 14.0, margin = 1.8, lams = [1.311])
    tm = pic_interlayer([0.6]; t_bus = 0.5, t_bar = 0.5, h = 0.04, L = 14.0, margin = 1.8, lams = [1.311], pol = :H)
    @test abs(tm.Tref[1] - 1) < 5e-3 && tm.residual < 1e-3
    @test 0 < 1 - tm.T[1] < 0.05 && 1 - tm.T[1] > 1 - te.T[1]              # TM reaches further into the oxide: the crossing costs more
    @test_throws ArgumentError pic_interlayer([0.6]; n_bar = PIC_N_SI, t_bar = 0.22, pol = :H)
    golden("ocssp90", "x_tm_loss_g06_h04" => 1 - tm.T[1]; rtol = 1e-4)
    @test_throws ArgumentError pic_winc([(La = 4.0, Lb = 4.0, A = 0.0)]; h = 0.04, pol = :X)
    w = pic_winc([(La = 4.0, Lb = 4.0, A = 0.3)]; h = 0.04, lams = [1.311], Ls = 6.0, Lm = 10.0, pol = :E, n_core = pic_soi_core_tm(), bend = :sin)
    @test 0.9 < w.bar[1] + w.cross[1] < 1.01 && 0 < w.cross[1] < 1
    # a run of twice the transit time leaves less field in the domain and does not change the splitting
    w1 = pic_winc([(La = 4.0, Lb = 4.0, A = 0.3)]; h = 0.04, lams = [1.311], Ls = 6.0, Lm = 10.0, bend = :sin)
    w2 = pic_winc([(La = 4.0, Lb = 4.0, A = 0.3)]; h = 0.04, lams = [1.311], Ls = 6.0, Lm = 10.0, bend = :sin, settle = 2.0)
    @test w2.residual < 0.5 * w1.residual
    @test w2.cross[1] ≈ w1.cross[1] atol = 2e-3
end

@testset "ocssp90: heater trenches" begin
    # heater: trenches keep the heat in the column (less power for pi) and away from the neighbour
    kw = (w_core = 0.6, t_core = 0.5, t_box = 4.0, t_clad = 2.0, w_heat = 3.0, dndT = 2.2e-5, k_si = 20.0, c_si = 2.2e6, h = 0.2, width = 40.0, dt = 1e-6, t_end = 300e-6, x_probe = 10.0)
    a = thermal_phase_shifter(; kw...); b = thermal_phase_shifter(; kw..., trench_at = 4.0)
    @test b.P_pi_mW < 0.8 * a.P_pi_mW && b.leak < 0.02 < a.leak && b.t_rise_us > a.t_rise_us
    @test a.P_pi_mW ≈ 1e3 * 1.31e-6 / (2 * 2.2e-5 * a.R) && 60 < a.P_pi_mW < 200
    d = thermal_phase_shifter(; kw..., trench_at = 4.0, trench_depth = 0.2)
    @test b.P_pi_mW < d.P_pi_mW <= a.P_pi_mW * (1 + 1e-9)                  # a shallow trench does little
    @test_throws ArgumentError thermal_phase_shifter(; kw..., trench_at = 1.0)
    golden("ocssp90", "heater_P_pi_trench_h02" => b.P_pi_mW; rtol = 1e-6)
end

