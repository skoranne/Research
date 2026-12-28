# Regression & physics tests for:
#   - src/calderon_szego.jl (Szegő unitary circle, rational quadrature, 2D Calderón BIE + cures)
#   - src/rf60ghz_radar.jl  (2-port RF transforms, Razavi 60 GHz LNA & VCO, phased array, FMCW,
#                            PIC-ASIC TW-MZM, JuliaXLS HLO + RedwoodHW roofline + GDN tracker)
using Test, LinearAlgebra, SpecialFunctions

include(joinpath(@__DIR__, "..", "src", "calderon_szego.jl"))
include(joinpath(@__DIR__, "..", "src", "rf60ghz_radar.jl"))
using .RF60GHzRadar

@testset "Szegő Unitary Circle & Rational Quadrature" begin
    # 1. Unitarity of Hessenberg & CMV matrices + identical nodes/weights
    δ = ComplexF64[-0.35 + 0.2im, 0.25 - 0.1im, -0.15 + 0.3im, 0.1 + 0.05im, -0.2, 0.12im, 0.08]
    u = cis(0.7)
    H = szego_hessenberg(δ, u)
    C = szego_cmv(δ, u)
    @test norm(H' * H - I) < 1e-13
    @test norm(C' * C - I) < 1e-13
    zh, wh = szego_rule(δ, u; form = :hessenberg)
    zc, wc = szego_rule(δ, u; form = :cmv)
    @test norm(zh - zc) < 1e-12
    @test norm(wh - wc) < 1e-12
    @test isapprox(sum(wc), 1.0; atol = 1e-13)
    @test all(w -> w > 0, wc)

    # 2. Exact integration of Poisson moments c_k = r^k by polynomial Szegő rule
    n = 12; r = 0.65 * cis(-0.3)
    zp, wp = szego_rule(poisson_deltas(n, r); form = :cmv)
    for k in 0:(n - 1)
        @test isapprox(apply_szego(z -> z^k, zp, wp), r^k; atol = 1e-12)
    end

    # 3. Rational Szegő unitary Möbius vs QZ pencil near unit circle (1 - |α| = 1e-8)
    # Non-cancelling positive Poisson kernel (1 - |α|^2)/|z - α|^2 (exact ∫ = 1.0) & Blaschke factor (exact ∫ = -Re(α))!
    α = (1.0 - 1e-8) * cis(0.5)
    f_pois(z) = (1.0 - abs2(α)) / abs2(z - α)
    f_blas(z) = real((z - α) / (1.0 - conj(α) * z))
    poles = fill(α, 15)
    zm, wm = rational_szego_rule(lebesgue_deltas(16), poles; method = :mobius)
    zq, wq = rational_szego_rule(lebesgue_deltas(16), poles; method = :pencil)
    err_m = abs(apply_szego(f_pois, zm, wm) - 1.0)
    err_q = abs(apply_szego(f_pois, zq, wq) - 1.0)
    @test err_m < 5e-8
    @test err_m < err_q
    @test abs(apply_szego(f_blas, zm, wm) + real(α)) < 1e-13

    # 4. O(n) equal-pole Blaschke closed-form matches dense Möbius on Poisson measure & exact Blaschke basis!
    α2 = 0.85 * cis(0.25)
    zcf, wcf = poisson_equal_pole_closed_form(24, α2)
    zmb, wmb = rational_szego_rule(poisson_deltas(24, α2), fill(α2, 23); method = :mobius)
    # Exact Blaschke basis B_k(z) = ((z - α2)/(1 - conj(α2) z))^k has exact Poisson integral 0 (k >= 1);
    # and f_p(z) = 1 / (1 - conj(α2) z) has exact Poisson integral 1 / (1 - |α2|^2)!
    f_blasch(z) = real(1.0 / (1.0 - conj(α2) * z)^2)
    ex_blasch = real(1.0 / (1.0 - abs2(α2))^2)
    @test isapprox(apply_szego(f_blasch, zcf, wcf), ex_blasch; rtol = 1e-12)
    @test isapprox(apply_szego(f_blasch, zcf, wcf), apply_szego(f_blasch, zmb, wmb); rtol = 1e-12)
    @test abs(apply_szego(z -> ((z - α2) / (1.0 - conj(α2) * z))^5, zcf, wcf)) < 1e-13

    # Negative test: insufficient poles throws ArgumentError
    @test_throws ArgumentError mobius_matrix(szego_cmv(lebesgue_deltas(8)), ComplexF64[0.5])
    @test_throws ArgumentError rational_szego_rule(lebesgue_deltas(8), fill(0.5, 7); method = :invalid)
end

@testset "2D Optimized Calderón BIE Solver & Breakdown Cures" begin
    # 1. Exact Calderón identity W*V = I/4 - K'^2 on smooth non-circular ellipse (odd N)
    C = curve_ellipse(1.0, 0.5, 97)
    k = 3.0
    V, Kp, K = assemble_bie_2d(C, k)
    W = FastMaueW(C, V, k)
    f = ComplexF64[cos(2 * t) + 0.5im * sin(3 * t) for t in C.t]
    lhs = W * (V * f)
    rhs = 0.25 .* f .- Kp * (Kp * f)
    @test norm(lhs - rhs) / norm(f) < 1e-12

    # 2. Odd-N Calderón O(1) conditioning vs even-N Nyquist trap
    C_odd  = curve_ellipse(1.0, 0.5, 65)
    C_even = curve_ellipse(1.0, 0.5, 64)
    Vo, _, _ = assemble_bie_2d(C_odd, k);  Wo = dense_W(FastMaueW(C_odd, Vo, k))
    Ve, _, _ = assemble_bie_2d(C_even, k); We = dense_W(FastMaueW(C_even, Ve, k))
    @test cond(Wo * Vo) < 6.0
    @test cond(Wo * Vo) < 0.2 * cond(Vo)
    @test cond(We * Ve) > 50.0 * cond(Wo * Vo)   # Nyquist zero destroys O(1) conditioning for even N!

    # 3. Exact 2D PEC Cylinder Mie Cross-Section across all 4 formulations
    a = 0.3; km = 2π
    M_mie = ceil(Int, km * a + 15)
    q_ex = (4.0 / (2a * km)) * (abs2(besselj(0, km * a) / hankelh1(0, km * a)) +
            2 * sum(abs2(besselj(m, km * a) / hankelh1(m, km * a)) for m in 1:M_mie))
    Cc = curve_circle(a, 97)
    u_inc = ComplexF64[cis(km * Cc.x[i, 1]) for i in eachindex(Cc.t)]
    du_inc = ComplexF64[im * km * Cc.nrm[i, 1] * cis(km * Cc.x[i, 1]) for i in eachindex(Cc.t)]
    θs = collect(2π .* (0:127) ./ 128)
    for mth in (:efie, :calderon, :calderon_reg, :cfie)
        φ, iters, relres = solve_tm_calderon(Cc, km, u_inc; method = mth, tol = 1e-11, du_inc = du_inc)
        _, σ = tm_farfield_2d(Cc, km, φ, θs)
        @test abs(σ / (2a) - q_ex) / q_ex < 1e-11
        @test relres < 1e-10
        @test iters <= 20
    end

    # 4. Low-frequency breakdown cure at k = 1e-6: stabilized Calderón solves in <= 10 iters
    klf = 1e-6
    u_lf = ComplexF64[cis(klf * C.x[i, 1]) for i in eachindex(C.t)]
    _, it_reg, rr_reg = solve_tm_calderon(C, klf, u_lf; method = :calderon_reg, tol = 1e-10)
    @test it_reg <= 10
    @test rr_reg < 1e-9

    # 5. Negative tests
    @test_throws ArgumentError solve_tm_calderon(Cc, km, u_inc; method = :cfie)
    @test_throws ArgumentError solve_tm_calderon(Cc, km, u_inc; method = :bogus)
end

@testset "RF Networks, Razavi 60 GHz LNA & VCO, Radar, PIC-ASIC & JuliaXLS" begin
    # 1. Exact round-trip multiport transforms & transmission line reciprocity/passivity
    Z = ComplexF64[52.0 + 18.0im  12.0 - 9.0im; 12.0 - 9.0im  48.0 + 14.0im]
    S = z_to_s(Z, 50.0)
    @test norm(s_to_z(S, 50.0) - Z) < 1e-11
    @test norm(y_to_s(z_to_y(Z), 50.0) - S) < 1e-11
    @test norm(abcd_to_s(s_to_abcd(S, 50.0), 50.0) - S) < 1e-11
    @test reciprocity_error(S) < 1e-12
    @test passivity_margin(S) > 0.0

    # Lossy 50 Ohm transmission line S21 equals exp(-alpha * L) exactly
    α_npm = 40.0; β_radm = 2π * 60e9 * 1.8 / C0_RF; L_tl = 1.5e-3
    S_tl = abcd_to_s(tline_abcd(50.0, ComplexF64(α_npm, β_radm), L_tl), 50.0)
    @test abs(S_tl[1, 1]) < 1e-12
    @test isapprox(abs(S_tl[2, 1]), exp(-α_npm * L_tl); rtol = 1e-12)
    @test passivity_margin(S_tl) > 0.0

    # Exact Rollett stability K analytical check on S = [0.2 0.1; 2.0 0.3] -> Δ = -0.14, K = 2.224
    S_k = ComplexF64[0.2 0.1; 2.0 0.3]
    st_k = rollett_stability(S_k)
    @test isapprox(st_k.Delta, -0.14; atol = 1e-13)
    @test isapprox(st_k.K, (1.0 - 0.04 - 0.09 + 0.14^2) / 0.4; atol = 1e-12)

    # 2. Razavi 60 GHz CMOS LNA physics: mitigated layout beats unshielded in gain AND NF, and is unconditionally stable
    r_id = simulate_razavi_lna_point(60e9; mode = :ideal)
    r_un = simulate_razavi_lna_point(60e9; mode = :unshielded, alpha_dbmm = 0.473, Q_ind = 12.0, L_ind_pH = 145.0)
    r_mt = simulate_razavi_lna_point(60e9; mode = :mitigated, alpha_dbmm = 0.280, Q_ind = 21.0, L_ind_pH = 145.0)
    @test r_id.S21_dB > r_mt.S21_dB > r_un.S21_dB + 2.0
    @test r_mt.NF_dB < r_un.NF_dB - 0.8
    @test r_mt.NF_dB > 2.5 && r_mt.NF_dB < 8.0
    @test r_mt.K > 1.0 && r_mt.B1 > 0.0

    # 3. Razavi 60 GHz LC VCO physics: higher PGS tank Q strictly reduces phase noise & raises FoM
    v_u = simulate_razavi_vco(; Q_ind = 12.0, L_tank_H = 145e-12)
    v_p = simulate_razavi_vco(; Q_ind = 22.0, L_tank_H = 145e-12)
    @test v_p.Q_tank > v_u.Q_tank
    @test v_p.L_1MHz_dBc < v_u.L_1MHz_dBc - 1.0
    @test v_p.FoM_dBc > v_u.FoM_dBc + 1.0
    @test v_p.f_min_ghz < 60.0 < v_p.f_max_ghz

    # 4. Dolph-Chebyshev array weights & exact sidelobe suppression
    w_c = dolph_chebyshev_weights(8, -30.0)
    @test length(w_c) == 8 && isapprox(w_c, reverse(w_c); atol = 1e-12) && all(x -> x > 0, w_c)
    # Check array factor peak sidelobe <= -29.5 dB
    ψs = range(-π, π, length = 2001)
    af = [abs(sum(w_c[m] * cis((m - 4.5) * ψ) for m in 1:8)) for ψ in ψs]
    af_db = 20 .* log10.(af ./ maximum(af))
    # Outside main lobe |ψ| > 1.25 rad, all sidelobes must be <= -29.5 dB!
    sll_max = maximum(af_db[abs.(ψs) .> 1.25])
    @test sll_max <= -29.5

    # 5. FMCW Range-Doppler peak localization accuracy
    rd = fmcw_range_doppler([(2.25, +7.8, 1.0)]; f0 = 60e9, B = 4e9, T_chirp = 25e-6, N_fast = 256, N_slow = 64, noise_sigma = 0.01)
    pk = argmax(rd.RD_dB)
    @test abs(rd.ranges_m[pk[1]] - 2.25) <= rd.dR_m
    @test abs(rd.vels_mps[pk[2]] - 7.8) <= rd.dv_mps

    # 6. PIC-ASIC 60 GHz TW-MZM: velocity matching dramatically expands 3-dB EO bandwidth
    fs = collect(1.0:1.0:80.0)
    eo_walk = [tw_mzm_eo_response(f * 1e9, 1.8, 0.45, 3.85, 2.5e-3) for f in fs]
    eo_vm   = [tw_mzm_eo_response(f * 1e9, 2.0, 0.30, 2.15, 2.5e-3) for f in fs]
    @test tw_mzm_3db_bw_ghz(fs, eo_vm) > 40.0
    @test tw_mzm_3db_bw_ghz(fs, eo_vm) > 2.0 * tw_mzm_3db_bw_ghz(fs, eo_walk)

    # 7. JuliaXLS HLO emission, RedwoodHW CMXM DFT speedup > 2x & GDN recurrent conservation
    hlo = build_radar_juliaxls_hlo()
    @test occursin("dot_general", hlo) && occursin("gdn_fwd_step", hlo) && occursin("fft2d_range_doppler", hlo)
    p_cv = profile_radar_redwood(; cmxm_dft = false)
    p_cm = profile_radar_redwood(; cmxm_dft = true)
    @test p_cm.total_cycles < 0.5 * p_cv.total_cycles
    @test p_cm.realtime_margin > 1.5

    # GDN zero-write pure decay identity AND non-zero beta=0.25 exact delta-rule 1-step identity
    q = randn(5, 2, 4); k = randn(5, 2, 4); v = randn(5, 2, 4)
    beta0 = zeros(5, 2); alpha_c = fill(0.8, 5, 2); S0 = randn(2, 4, 4)
    Y0, S_end = gdn_radar_track(q, k, v, beta0, alpha_c, S0)
    @test norm(S_end - (0.8^5) * S0) < 1e-13
    @test norm(Y0[1, 1, :] - S0[1, :, :] * q[1, 1, :]) < 1e-13
    # Non-zero beta=0.25 exact 1-step check
    q1 = q[1:1, :, :]; k1 = k[1:1, :, :]; v1 = v[1:1, :, :]
    b1 = fill(0.25, 1, 2); a1 = fill(0.9, 1, 2)
    _, S1 = gdn_radar_track(q1, k1, v1, b1, a1, S0)
    khat = k1[1, 1, :] ./ (norm(k1[1, 1, :]) + 1e-6)
    S1_ex = 0.9 * (1.0 - 0.25) * S0[1, :, :] + 0.25 * (khat * v1[1, 1, :]')
    @test norm(S1[1, :, :] - S1_ex) < 1e-13
end
