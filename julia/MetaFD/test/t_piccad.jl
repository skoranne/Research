# PIC component CAD (src/pic_cad.jl, add-on on top of pic2d.jl): geometry helpers, the heat solver against its exact
# properties, and the components on coarse grids against symmetry and power conservation. The component numbers at
# the grids of scripts/88_pic_cad.jl are compared there with the published values; here they are pinned as goldens.
addon("fdtd2d_te.jl"); addon("pic2d.jl"); addon("pic_cad.jl")

@testset "piccad: spline, taper, parabola" begin
    f = pcad_spline(PCAD_ZHANG13)
    @test all(f((i - 1) / 12) ≈ PCAD_ZHANG13[i] for i in 1:13)                 # passes through the 13 widths
    @test f(0.0) == 0.5 && f(1.0) ≈ 1.2 && f(-1.0) == f(0.0) && f(2.0) ≈ f(1.0)
    @test maximum(f(t) for t in 0:0.001:1) < 1.45 && minimum(f(t) for t in 0:0.001:1) > 0.48   # no overshoot of the outline
    g = pcad_spline([0.0, 1.0, 4.0, 9.0, 16.0, 25.0, 36.0])                   # x^2 on 0..6: interior points nearly exact
    @test g(2.5 / 6) ≈ 6.25 atol = 0.02
    lin = pcad_spline([1.0, 2.0, 3.0, 4.0])
    @test all(lin(t) ≈ 1 + 3t for t in 0:0.1:1)                                # a straight line is reproduced
    @test_throws ArgumentError pcad_spline([1.0, 2.0])
    @test pcad_cos_taper(0.0, 0.35, 1.1, 5.3) == 0.35 && pcad_cos_taper(5.3, 0.35, 1.1, 5.3) ≈ 1.1
    @test pcad_cos_taper(2.65, 0.35, 1.1, 5.3) ≈ 0.725                         # midpoint, as w = 0.35 + 0.75 (1 - cos(pi s / 5.3)) / 2
    @test pcad_cos_taper(1e-4, 0.35, 1.1, 5.3) - 0.35 < 1e-8                   # zero slope at the narrow end
    x = collect(0.0:0.1:1.0); y = (x .- 0.437) .^ 2
    @test pcad_parabola_min(x, y, argmin(y)) ≈ 0.437 atol = 1e-12
    @test pcad_parabola_min(x, y, 1) == x[1]
    xf = collect(0.0:0.02:1.0)
    @test pcad_resonances(xf, 1 .- 0.9 .* exp.(-((xf .- 0.437) ./ 0.1) .^ 2)) ≈ [0.437] atol = 2e-3
    @test isempty(pcad_resonances(x, fill(0.9, length(x))))
    @test pcad_centre(9.3, 0.04) ≈ (round(Int, 9.3 / 0.04) + 1) * 0.04 / 2
end

@testset "piccad: effective index and MMI estimate" begin
    @test pcad_core() ≈ 2.84976 atol = 1e-4                                    # TE0 of 220 nm Si (3.478) in SiO2 (1.444) at 1550 nm
    @test PCAD_N_SIO2_1550 < pcad_core(t = 0.161) < pcad_core() < PCAD_N_SI_1550
    L = pcad_mmi_estimate(3.0)
    @test L ≈ 8.48 atol = 0.02                                                 # the gallery's closed-form estimate is 8.56 um
    @test pcad_mmi_estimate(6.0) / L ≈ 4 rtol = 0.12                           # ~ W_eff^2
end

@testset "piccad: heat conduction" begin
    n = 121; c = (n + 1) ÷ 2
    k = fill(1.38, n, n); q = zeros(n, n)
    disc = [(i, j) for i in 1:n, j in 1:n if hypot(i - c, j - c) <= 5]
    for (i, j) in disc; q[i, j] = 100.0 / length(disc); end
    T, its, res = pcad_heat(k, q)
    @test res < 1e-8 && its > 10
    out = 2 * sum(1.38 * (T[2, j] - 300) for j in 2:n-1) + 2 * sum(1.38 * (T[i, 2] - 300) for i in 2:n-1)
    @test out ≈ 100 rtol = 1e-6                                                # all the heat leaves through the boundary
    @test all(T[1, :] .== 300) && all(T[:, end] .== 300) && minimum(T) >= 300 - 1e-9
    @test T[c+12, c] ≈ T[c-12, c] rtol = 1e-9                                  # symmetry
    @test T[c, c+12] ≈ T[c+12, c] rtol = 1e-9
    @test T[c+10, c] - T[c+20, c] ≈ 100 / (2π * 1.38) * log(2) rtol = 0.02     # logarithmic profile of a line source
    T2, _, _ = pcad_heat(2 .* k, q); T3, _, _ = pcad_heat(k, 3 .* q)
    @test maximum(T2 .- 300) ≈ maximum(T .- 300) / 2 rtol = 1e-6               # dT ~ q / k
    @test maximum(T3 .- 300) ≈ 3 * maximum(T .- 300) rtol = 1e-6
    kb = copy(k); kb[c+8:c+12, :] .= 148.0                                      # a silicon bar to the heat sink cools the source
    @test maximum(pcad_heat(kb, q)[1]) < maximum(T) - 1
    @test pcad_heat(k, zeros(n, n))[1] == fill(300.0, n, n)
    @test_throws DimensionMismatch pcad_heat(k, zeros(n, n + 1))
    # layered wall: two materials in series between two cold sides, heated mid-plane line: the hotter side is the poorer conductor
    kl = fill(1.0, n, n); kl[1:c, :] .= 10.0; ql = zeros(n, n); ql[c, 30:n-30] .= 1.0
    Tl = pcad_heat(kl, ql)[1]
    @test Tl[c+20, c] > Tl[c-20, c]
end

@testset "piccad: thermal tuning estimate" begin
    s, ng, dn = pcad_ring_estimate(10.0)
    @test 0.5PCAD_DNDT_SI < dn < 1.2PCAD_DNDT_SI                               # most of the mode is in the silicon
    @test PCAD_N_SI_1550 < ng < 5.0                                             # strong confinement: n_g above the bulk index
    @test s ≈ 1.55 * dn * 10 / ng
    @test pcad_ring_estimate(20.0)[1] ≈ 2s
    @test 0.07 < 1e3 * s / 10 < 0.09                                            # nm/K; the gallery's estimate is 7.14 nm / 89.6 K = 0.080
end

@testset "piccad: Y junction, coarse grid" begin
    r = pcad_yjunction(h = 0.08, lams = [1.50, 1.55, 1.60], Ls = 6.0)
    @test r.T1 ≈ r.T2 rtol = 1e-6                                              # mirror symmetry of layout and grid
    @test all(0.40 .< r.T1 .< 0.5001)                                           # no more than half the power per arm
    @test all(0 .<= r.excess_dB .< 0.6) && all(r.R .< 0.02) && r.residual < 1e-4
    @test all(r.arm1_dB .≈ r.excess_dB .+ 10 * log10(2))
    golden("piccad", "yjunction_h08_T1_1550" => r.T1[2]; rtol = 1e-5)
    @test_throws ArgumentError pcad_yjunction(widths = [0.5, 0.8, 1.0], h = 0.08)
    @test_throws ArgumentError pcad_yjunction(h = 0.2, lams = [1.55])          # too coarse for the port monitors
    @test r.sim.mons[1].idx[2] - r.sim.mons[1].idx[1] == 2                      # two cells between planes at 80 nm
end

if tier_on(:full)
    @testset "piccad: MMI, crossing and heated ring, coarse grids" begin
        m = pcad_mmi([6.5, 7.9, 9.1]; h = 0.08)
        @test m.T1 ≈ m.T2 rtol = 2e-3
        @test all(m.T1 .+ m.T2 .< 1.0001)
        @test m.best == 2                                                       # 7.9 um, as on the 20 nm grid of scripts/88_pic_cad.jl
        @test m.excess_dB[1, 2] < 1.5 < m.excess_dB[1, 1]                       # 1.03 dB at 80 nm cells; far lengths lose several dB
        golden("piccad", "mmi_h08_excess_L7p9" => m.excess_dB[1, 2]; rtol = 1e-4)
        c = pcad_crossing(h = 0.08, lams = [1.31])
        @test 0.5 < c.T[1] < 1.0001 && c.X[1] < 0.02 && c.R[1] < 0.02
        golden("piccad", "crossing_h08_T_1310" => c.T[1]; rtol = 1e-4)
        g = pcad_ring(h = 0.05)
        @test length(g.resonances[1]) >= 2 && length(g.resonances[2]) >= 2       # two resonances in 1500-1600 nm, cold and heated
        @test g.dT_mean > 10 && g.dT_max >= g.dT_mean
        @test g.lam_hot > g.lam_cold                                            # heating red-shifts the resonance
        @test 0.9 < g.shift_nm / g.estimate_nm < 1.1                            # within 10 % of the first-order estimate
        @test 0.07 < g.shift_nm / g.dT_mean < 0.085                            # nm/K (the gallery reports 0.085)
        @test_throws ArgumentError pcad_ring(r_heater = 3.0, h = 0.05)
    end
end
