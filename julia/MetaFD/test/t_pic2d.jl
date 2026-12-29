# 2D PIC component harness (src/pic2d.jl, add-on on top of fdtd2d.jl / fdtd2d_te.jl): slab modes, sub-pixel fill,
# Mach-Zehnder algebra, guided-mode source and three-plane modal monitor on both 2D solvers, interlayer crossing,
# directional coupler. References: the analytic slab-mode dispersion relation, power conservation, the quadrature
# phase of a symmetric coupler; goldens from this grid (h = 40 nm; scripts/86_pg_ocs.jl uses 20 nm).
addon("fdtd2d_te.jl"); addon("pic2d.jl")

@testset "pic2d: slab modes, MZI algebra" begin
    for pol in (:E, :H), (n1, n2, w, lam) in ((3.5035, 1.4468, 0.22, 1.31), (1.995, 1.4468, 0.4, 1.27), (2.99, 1.4468, 0.4, 1.33))
        md = pic_slab_mode(n1, n2, w, lam; pol = pol); ne = md.neff
        @test n2 < ne < n1
        κ = 2π / lam * sqrt(n1^2 - ne^2); γ = 2π / lam * sqrt(ne^2 - n2^2)
        @test tan(κ * w / 2) ≈ (pol == :E ? 1 : n1^2 / n2^2) * γ / κ rtol = 1e-9        # even-mode dispersion relation
        @test md.profile(0.1) == md.profile(-0.1)
        @test md.profile(w / 2 - 1e-9) ≈ md.profile(w / 2 + 1e-9) rtol = 1e-6           # continuity at the interface
        @test md.profile(w / 2 + 0.3) ≈ md.profile(w / 2) * exp(-γ * 0.3) rtol = 1e-9
    end
    @test pic_slab_mode(3.5, 1.45, 50.0, 1.31; pol = :E).neff ≈ 3.5 atol = 1e-3          # wide slab -> core index
    @test isnan(pic_slab_mode(1.995, 1.4468, 0.2, 1.31; pol = :E, m = 1).neff)           # first odd mode is cut off
    @test pic_slab_mode(1.995, 1.4468, 1.2, 1.31; pol = :E, m = 1).profile(0.0) ≈ 0 atol = 1e-12
    @test pic_slab_mode(3.5, 1.45, 0.22, 1.31; pol = :H).neff < pic_slab_mode(3.5, 1.45, 0.22, 1.31; pol = :E).neff
    @test_throws ArgumentError pic_slab_mode(3.5, 1.45, 0.22, 1.31; pol = :X)
    @test pic_soi_core() ≈ 2.99127 atol = 1e-4
    m = pic_mzi(0.5)
    @test m.cross0 ≈ 1
    @test m.bar0 ≈ 0 atol = 1e-15
    @test m.barpi ≈ 1
    @test m.crosspi ≈ 0 atol = 1e-15
    for (k1, k2) in ((0.4, 0.4), (0.45, 0.6), (0.1, 0.9))
        m = pic_mzi(k1, k2)
        @test m.cross0 + m.bar0 ≈ 1 && m.crosspi + m.barpi ≈ 1                           # lossless: unitary
    end
    @test pic_mzi(0.4).barpi ≈ 1 && pic_mzi(0.4).bar0 ≈ (1 - 2 * 0.4)^2                 # identical couplers
    @test pic_mzi(0.5; il_dc = 0.1, il_arm = 0.05).cross0 ≈ 10^(-0.025)
    # sub-pixel fill: a half-plane cuts the cells on the boundary in half, normal along x
    w, n1, n2 = pic_fill((x, y) -> x <= 0.5, 0:0.1:1, 0:0.1:1, 0.1)
    @test w[5, 3] == 1 && w[7, 3] == 0
    @test w[6, 3] ≈ 0.5
    @test n1[6, 3] ≈ 1
    @test n2[6, 3] ≈ 0 atol = 1e-12
    @test pic_eps_inplane(0.5, 1.0, 4.0, 1.0) ≈ 1.6 && pic_eps_inplane(0.5, 0.0, 4.0, 1.0) ≈ 2.5
end

@testset "pic2d: port weight is the 1/eps_x of the grid" begin
    # The modes of the discrete solver are orthogonal with the weight 1/eps_x of its own grid, cells cut by an edge
    # included. Guides 0.5 um wide at 80 nm: the edges cut cells at 5/8 (centred on a node) and at other fractions.
    n1 = 2.85; n2 = 1.444; h = 0.08; W = 0.5
    for shift in (0.0, 0.01, 0.02, 0.04)
        xc = 20.5h + shift
        sim = PICSim(:H, [[((x, y) -> abs(x - xc) <= W / 2, n1^2)]], 41h, 20h, h; eps_bg = n2^2, lams = [1.55], npml = 5)
        rng, phi, wt, ne = pic_port_profile(sim, :y, xc, W, n1, n2, 1.55; halfspan = 1.2)
        on = phi[:, 1] .!= 0                                                             # nodes within the half span
        @test wt[on, 1] ≈ 1 ./ sim.st.einfx[rng[on], 10, 1] rtol = 1e-12
        @test count(x -> 1 / n1^2 + 1e-9 < x < 1 / n2^2 - 1e-9, wt) == 2                 # both edge cells are partly filled
    end
end

@testset "pic2d: FDTD mode source and three-plane monitor on straight guides (both solvers)" begin
    # h = 0.04: measured neff within 2.5e-3 of the analytic slab mode (discretisation), lossless to 1e-3,
    # reflection floor of the forward/backward separation below -70 dB, pulse gone at the end.
    for (pol, n1) in ((:E, PIC_N_SIN), (:H, pic_soi_core()))
        r = pic_straight(pol; n_core = n1, n_clad = PIC_N_SIO2, width = 0.4, L = 8.0, h = 0.04, lams = [1.271, 1.331])
        @test maximum(abs.(r.neff_fdtd .- r.neff_slab)) < 2.5e-3
        @test maximum(abs.(r.T .- 1)) < 1e-3
        @test maximum(r.R) < 1e-7
        @test r.residual < 1e-6
        pol == :H && golden("pic2d", "straight_H_neff_1271" => r.neff_fdtd[1]; rtol = 1e-6)
    end
end

@testset "pic2d: interlayer crossing and directional coupler (coarse grid)" begin
    r = pic_interlayer([0.3, 0.8]; h = 0.04, L = 14.0, margin = 1.6, lams = [1.311])
    @test abs(1 - r.T[1, 2]) < 1e-3 < 0.01 < 1 - r.T[1, 1] < 0.2      # 0.8 um gap: ~4e-4; 0.3 um: ~2 %
    @test abs(r.T[1, 1] - r.Tnear[1, 1]) < 3e-3                        # the two output monitors agree
    @test_throws ArgumentError pic_interlayer([0.3]; L = 8.0)
    @test abs(r.Tref[1] - 1) < 2e-3 && r.Rref[1] < 1e-7                # the reference member is a clean straight guide
    d = pic_dc([0.0, 6.0]; h = 0.04, lams = [1.311], Ls = 6.0, lead = 3.0)
    @test all(0.97 .< d.bar .+ d.cross .< 1.005)                       # power conservation (bend + grid loss < 3 %)
    @test d.cross[1, 2] > 10 * d.cross[1, 1] > 0.03                    # bends alone couple < 1 %, 6 um of coupler ~ 13 %
    @test maximum(d.R) < 1e-3 && maximum(d.iso) < 1e-3
    @test all(abs.(abs.(d.phase) .- π / 2) .< 0.1)                     # symmetric coupler: quadrature outputs
    golden("pic2d", "dc_h04_cross_L6" => d.cross[1, 2]; rtol = 1e-4)
end

@testset "pic2d: wavelength-insensitive coupler model, arm bump, quasi-TM coupler" begin
    # bump geometry: zero at both ends, amplitude at the centre, extra length pi^2 A^2 / (4 L) for a shallow bump
    @test pic_bump(3.0, 3.0, 10.0, 0.8)[1] == 0
    @test pic_bump(13.0, 3.0, 10.0, 0.8)[1] ≈ 0 atol = 1e-12
    @test all(pic_bump(8.0, 3.0, 10.0, 0.8) .≈ (0.8, 1.0))
    @test pic_bump_extra(40.0, 0.2) ≈ π^2 * 0.2^2 / (4 * 40.0) rtol = 1e-3
    @test pic_bump_extra(14.0, 0.9) > π^2 * 0.9^2 / (4 * 14.0) * 0.97 && pic_bump_extra(14.0, 0.0) == 0
    A = pic_bump_amp(14.0, 0.9, 0.335)
    @test pic_bump_extra(14.0, 0.9 + A) - pic_bump_extra(14.0, 0.9) ≈ 0.335 atol = 1e-9
    # circuit model: no delay -> the two couplers add their phases; a delay of pi subtracts them
    c0 = [0.1, 0.12]; c1 = [0.04, 0.05]; ne = [2.6, 2.6]; lams = [1.3, 1.3]
    @test pic_winc_model(c0, c1, ne, lams, 7.0, 4.0, 0.0) ≈ [sin(2 * 0.1 + 0.04 * 11)^2, sin(2 * 0.12 + 0.05 * 11)^2]
    @test pic_winc_model(c0, c1, ne, lams, 7.0, 4.0, 1.3 / 2.6 / 2) ≈ [sin(0.04 * 3)^2, sin(0.05 * 3)^2]
    @test all(0 .<= pic_winc_model(c0, c1, ne, lams, 20.0, 9.0, 0.3) .<= 1)
    # the design search flattens a coupler whose phase grows by 25 % across the band
    c0 = [0.086, 0.094, 0.103, 0.111]; c1 = [0.0407, 0.0439, 0.0473, 0.0510]; ne = [2.614, 2.603, 2.592, 2.581]
    e, La, Lb, dL = pic_winc_design(c0, c1, ne, PIC_OBAND)
    k = pic_winc_model(c0, c1, ne, PIC_OBAND, La, Lb, dL)
    @test e == maximum(abs.(k .- 0.5)) && e < 0.01 && La >= Lb
    single = [sin(c0[f] + c1[f] * (π / 4 - c0[3]) / c1[3])^2 for f in 1:4]              # one coupler, 3 dB at 1311 nm
    @test maximum(k) - minimum(k) < 0.1 * (maximum(single) - minimum(single))
    @test_throws ArgumentError pic_winc([(La = 4.0, Lb = 4.0, A = 3.0)]; h = 0.04)      # the bulge would leave the domain
    # FDTD, coarse grid: the delay changes the splitting ratio, power is conserved
    w = pic_winc([(La = 4.0, Lb = 4.0, A = 0.0), (La = 4.0, Lb = 4.0, A = 0.5)]; h = 0.04, lams = [1.311], Ls = 6.0, Lm = 10.0)
    @test all(0.96 .< w.bar .+ w.cross .< 1.005)
    @test abs(w.cross[1, 2] - w.cross[1, 1]) > 0.05
    @test maximum(w.R) < 1e-3
    # quasi-TM (Ez solver, TM slab index) couples several times more strongly than quasi-TE over the same coupler
    @test pic_soi_core_tm() ≈ 2.3991 atol = 1e-4
    tm = pic_dc([4.0]; pol = :E, n_core = pic_soi_core_tm(), h = 0.04, lams = [1.311], Ls = 6.0)
    te = pic_dc([4.0]; h = 0.04, lams = [1.311], Ls = 6.0)
    @test tm.cross[1, 1] > 4 * te.cross[1, 1] > 0.1
    @test 0.97 < tm.bar[1, 1] + tm.cross[1, 1] < 1.005
    golden("pic2d", "dc_tm_h04_cross_L4" => tm.cross[1, 1], "winc_h04_cross_A0" => w.cross[1, 1]; rtol = 1e-4)
end
