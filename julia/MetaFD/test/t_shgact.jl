# Second-harmonic generation as an activation function (src/shg_act.jl). References: the SiLU identity, energy conservation and the undepleted
# limit (closed forms), Zelmon's index against Jundt's, sinc^2 of phase mismatch, SI power flow, and chi2 FDTD against the closed form.
addon("fdtd2d_te.jl"); addon("pic2d.jl"); addon("pic_trans.jl"); addon("shg_act.jl")

@testset "shgact: transfer curves" begin
    for y in -12:0.37:12; @test y / 2 + shga_out(y / 2) ≈ silu(y) atol = 1e-13; end                 # SiLU = input + harmonic, exactly
    @test shga_out(0.0, 0.3) == 0.3 && shga_out(0.0, -0.3) == -0.3 && shga_out(0.0) == 0.0          # no pump: the harmonic passes
    for (u, v) in ((0.4, 0.0), (1.3, -0.7), (0.55, -1.5), (0.55, 1.5), (3.0, 0.2))
        a, b = shga_cmt(u, v)
        @test b ≈ shga_out(u, v) atol = 1e-7
        @test abs2(a) + abs2(b) ≈ u^2 + v^2 rtol = 1e-8                                               # photon energy is conserved
    end
    for d in (1.0, 2.5, 5.0); @test abs2(shga_cmt(1e-3; delta = d)[2]) / 1e-12 ≈ (sin(d / 2) / (d / 2))^2 rtol = 1e-4; end
    a, b = shga_cmt(0.0, 0.5; l1 = 0.2, l2 = 0.6); @test abs(b) ≈ 0.5exp(-0.3) rtol = 1e-9
    a, b = shga_cmt(1e-4, 0.0; l1 = 0.2, l2 = 0.6); @test abs(a) ≈ 1e-4exp(-0.1) rtol = 1e-6
    @test abs(shga_cmt(1e-3; bow = 6.0)[2]) < 0.99abs(shga_cmt(1e-3)[2])                             # a tuned mean does not undo a gradient
    @test abs(shga_cmt(1e-3; bow = 6.0)[2]) ≈ abs(shga_cmt(1e-3; bow = -6.0)[2]) rtol = 1e-9
    gap(P) = abs(shga_domains(1.5, P)[2]) - shga_out(1.5)
    @test gap(8) < 0; @test gap(8) / gap(16) ≈ 4 rtol = 0.02                                             # resolved domains tend to the average as 1/periods^2
end

@testset "shgact: fits and tolerances" begin
    @test shga_silu_error(4.0)[1] < 1e-7; @test shga_silu_error(4.0)[2] ≈ 1 atol = 1e-6
    e = [shga_silu_error(4.0; delta = d)[1] for d in (0.2, 0.5, 1.0)]; @test issorted(e) && e[1] > 0
    dm = shga_delta_max(1 / 32; ymax = 4.0); @test shga_silu_error(4.0; delta = dm)[1] ≈ 1 / 32 rtol = 1e-3
    bm = shga_delta_max(1 / 32; ymax = 4.0, of = :bow); @test bm > dm
    @test shga_silu(2.0; l1 = 0.05, l2 = 0.1) < silu(2.0)
    r = shga_relu_fit(2.0); xs = range(-2, 2; length = 201)
    @test maximum(abs(r.gain * shga_out(r.bias, x) - relu(x)) for x in xs) / 2 ≈ r.err atol = 1e-12
    @test r.err > 0.1                                                                                # a rounded ReLU, not an 8-bit one
    d1, n1 = shga_square(0.1, 1e6); d2, n2 = shga_square(0.2, 1e6)
    @test d2 / d1 ≈ 4 rtol = 0.03                                                                     # distortion u^2/3 at the edge ...
    @test n1 / n2 ≈ 4 rtol = 0.02                                                                     # ... against noise 1/u^2
    @test shga_square(0.1, 4e6)[2] ≈ n1 / 2 rtol = 1e-9
    @test shga_energy(8e-3, 40e-12; yrms = 2.0) ≈ 8e-3 * 40e-12
    golden("shgact", "delta_max_4" => dm, "bow_max_4" => bm, "relu_err_2" => r.err, "relu_bias_2" => r.bias, "square_dist_02" => d2; rtol = 1e-6)
end

@testset "shgact: guide" begin
    for l in (0.6555, 1.064, 1.311, 1.55); @test shga_ne(l) ≈ MetaFD.sellmeier_LN(l) atol = 6e-4; end # Jundt against Zelmon
    @test 2e-5 < (shga_ne(1.311, 34.5) - shga_ne(1.311, 24.5)) / 10 < 5e-5 && shga_ne(0.6555, 34.5) - shga_ne(0.6555, 24.5) > shga_ne(1.311, 34.5) - shga_ne(1.311, 24.5)
    # eta from the plane-wave law: dE2/dz = w d E1^2/(n2 c) (peak fields), P = n eps0 c E^2 A/2
    n1, n2, Ar, l = 1.9, 2.1, 0.5e-12, 1.311e-6; e0, c = MetaFD.EPS0, MetaFD.C0; d = 2 / π * 25.2e-12; E1 = sqrt(2 / (n1 * e0 * c * Ar))
    E2 = 2π / l * d * E1^2 / n2 * 1e-2
    @test shga_eta(1.311, n1, n2, 0.5) ≈ n2 * e0 * c * E2^2 * Ar / 2 rtol = 1e-9
    g = shga_guide(0.8, 0.6; h = 0.05)
    @test g.nodeless && 1.45 < g.n1 < shga_ne(1.311) && g.n1 < g.n2 < shga_ne(0.6555)
    @test 0.48 / 3 < g.area < 3 * 0.48 && g.period ≈ 1.311 / 2 / (g.n2 - g.n1)
    @test shga_guide(0.8, 0.6; h = 0.05, d33 = 12.6).eta ≈ g.eta / 4 rtol = 1e-9
    @test shga_guide(0.8, 0.6).eta ≈ g.eta rtol = 0.01                                                # half the grid step
    s = shga_sensitivity(0.8, 0.6; h = 0.05)
    @test s.dt < 0 && s.dw < 0 && s.dT > 0 && s.walkoff_ps_cm > 0
    @test shga_mismatch(0.8, 0.605; h = 0.05) - shga_mismatch(0.8, 0.595; h = 0.05) ≈ 10s.dt rtol = 0.02
    golden("shgact", "eta" => g.eta, "period" => g.period, "dt" => s.dt, "dT" => s.dT, "walkoff" => s.walkoff_ps_cm; rtol = 1e-5)
end

@testset "shgact: chi2 FDTD" begin
    ln = lithium_niobate(:e); h = 0.6555 / 2.2 / 12; dt = 0.9h / MetaFD.stability_rho(MetaFD.STAGGERED[:compact4])
    @test shga_grid_index(ln, 1.311, 1e-4, 5e-5, :compact4) ≈ MetaFD.sellmeier_LN(1.311) atol = 1e-7     # fine grid: the crystal's own index
    err(q) = shga_grid_index(ln, 0.6555, q * h, q * dt, :compact4) - MetaFD.sellmeier_LN(0.6555)
    @test -5e-3 < err(1) < -1e-3                                                                          # coarse grid: the leapfrog makes light faster ...
    @test err(0.25) / err(0.125) ≈ 4 rtol = 0.02                                                          # ... to second order in the step
    jobs = [(0.1, 0.0, 0.0), (0.3, 0.0, 0.0), (0.0, 0.05, 0.0), (0.1, 0.0, 0.0)]; r = Vector{Any}(undef, 4)
    Threads.@threads :greedy for i in 1:4; r[i] = shga_fdtd(jobs[i]...; periods = 4, ppw = 12, poled = i < 4); end
    @test all(x -> x.fails == 0, r)
    @test abs(r[1].a2) * r[1].scale ≈ shga_out(r[1].u) rtol = 3e-3                                       # harmonic, no fitted number
    @test abs(r[2].a2) * r[2].scale ≈ abs(shga_domains(r[2].u, 4)[2]) rtol = 3e-3                         # depleted: the domains are resolved
    @test abs(r[2].a1) / 0.3 ≈ abs(shga_domains(r[2].u, 4)[1]) / r[2].u rtol = 5e-3
    @test abs(r[3].a2) ≈ 0.05 rtol = 2e-3                                                                 # launched harmonic arrives as asked
    @test abs(r[4].a2) < 0.05abs(r[1].a2)                                                                 # one domain: no growth
    golden("shgact", "fdtd_v_01" => abs(r[1].a2) * r[1].scale, "fdtd_v_03" => abs(r[2].a2) * r[2].scale; rtol = 1e-6)
end
