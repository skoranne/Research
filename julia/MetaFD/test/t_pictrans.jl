# Layer transitions and fibre facets (src/pic_trans.jl, add-on to pic2d.jl): effective-index mapping, multilayer slab
# modes, eigenmode expansion of a vertical coupler, the same structure in the 2D FDTD, cross-section tip modes and
# Gaussian overlap. References: the analytic slab dispersion relation, the beat length of two coupled slabs, the FDTD
# of pic2d.jl on short devices, the effective-index method for a wide strip; goldens from these grids.
addon("fdtd2d_te.jl"); addon("pic2d.jl"); addon("pic_trans.jl")
using LinearAlgebra

@testset "pictrans: equivalent index, stack modes" begin
    lam = 1.311; t = 0.4
    for w in (0.2, 0.4, 1.0)
        ne = pic_equiv_index(w; t = t, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = lam)
        ns = pic_slab_mode(PIC_N_SIN, PIC_N_SIO2, t, lam; pol = :E).neff
        @test pic_slab_mode(ne, PIC_N_SIO2, t, lam; pol = :E).neff ≈ pic_slab_mode(ns, PIC_N_SIO2, w, lam; pol = :H).neff atol = 1e-9   # the definition
        @test PIC_N_SIO2 < ne < PIC_N_SIN
    end
    v = [pic_equiv_index(w; t = t, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = lam) for w in (0.15, 0.3, 0.6, 1.0, 3.0)]
    @test issorted(v) && v[end] > 1.97                                   # wider strip, higher index; a very wide one tends to the film
    # one slab: the finite-difference mode against the dispersion relation
    win = (-4.0, 4.0)
    m = pic_stack_modes([(0.0, 0.4, 1.909)], PIC_N_SIO2, lam; nmodes = 2, dx = 0.005, window = win)
    @test m.neff[1] ≈ pic_slab_mode(1.909, PIC_N_SIO2, 0.4, lam; pol = :E).neff atol = 2e-4
    @test sum(abs2, m.E[:, 1]) * 0.005 ≈ 1 && abs(dot(m.E[:, 1], m.E[:, 2])) * 0.005 < 1e-10
    @test m.neff[2] < PIC_N_SIO2                                         # single-mode slab: the second mode belongs to the box
    # two equal slabs: even and odd supermode, splitting falls by a constant factor per unit of gap
    sp = Float64[]
    for g in (0.3, 0.5, 0.7)
        s = pic_stack_modes([(0.0, 0.4, 1.909), (0.4 + g, 0.4, 1.909)], PIC_N_SIO2, lam; nmodes = 2, dx = 0.005, window = (-4.0, 4.8 + g))
        c = 0.2 + g / 2; i0 = findfirst(>=(c), s.xs)                     # mirror plane between the slabs
        @test all(s.E[i0+j, 1] * s.E[i0-1-j, 1] > 0 for j in (30, 60)) && all(s.E[i0+j, 2] * s.E[i0-1-j, 2] < 0 for j in (30, 60))
        push!(sp, s.neff[1] - s.neff[2])
    end
    @test sp[1] / sp[2] ≈ sp[2] / sp[3] rtol = 0.05                      # exp(-gamma gap)
    gam = 2π / lam * sqrt(pic_slab_mode(1.909, PIC_N_SIO2, 0.4, lam; pol = :E).neff^2 - PIC_N_SIO2^2)
    @test log(sp[1] / sp[2]) / 0.2 ≈ gam rtol = 0.05
end

@testset "pictrans: eigenmode expansion against coupled slabs and the FDTD" begin
    lam = 1.311; nh = 1.909; lead(nA, nB) = ([nA[1]; nA; 0.0], [0.0; nB; nB[end]])
    s = pic_stack_modes([(0.0, 0.4, nh), (0.7, 0.4, nh)], PIC_N_SIO2, lam; nmodes = 2, dx = 0.01, window = (-3.2, 3.9))
    Lc = lam / (2 * (s.neff[1] - s.neff[2]))                               # full transfer
    r1 = pic_transition_eme(lead(fill(nh, 98), fill(nh, 98))...; gap = 0.3, lam = lam, dy = Lc / 98, nmodes = 4)     # slab A alone leads in
    r2 = pic_transition_eme(lead(fill(nh, 98), fill(nh, 98))...; gap = 0.3, lam = lam, dy = Lc / 196, nmodes = 4)
    @test 0.97 < r1.T <= 1 + 1e-9                                          # full transfer after the beat length
    @test r2.T ≈ 0.5 atol = 0.03
    @test r1.guided <= 1 + 1e-9 && r1.conf_in > 0.7 && r1.conf_out > 0.7
    @test pic_transition_eme(fill(nh, 20), fill(nh, 20); gap = 0.3, lam = lam).T ≈ 1 atol = 1e-9    # a supermode of the pair stays what it is
    @test_throws ArgumentError pic_transition_eme([nh, nh], [nh]; lam = lam)
    # adiabatic hop: a longer taper loses less; power never exceeds the input
    taper(K) = [pic_equiv_index(1.0 + (0.3 - 1.0) * (k - 0.5) / K; t = 0.4, n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = lam) for k in 1:K]
    Ts = [(a = taper(K); pic_transition_eme(lead(a, reverse(a))...; gap = 0.45, lam = lam, nmodes = 4).T) for K in (30, 60, 120)]
    @test issorted(Ts) && Ts[end] > 0.96 && Ts[1] < 0.7 && all(<=(1 + 1e-9), Ts)
    golden("pictrans", "eme_sin_hop_T_K60" => Ts[2]; rtol = 1e-6)
    # the same sectioned structures in the FDTD: equal slabs over a transfer length, and unequal layers (Si under SiN)
    nA = fill(nh, 10); e = [pic_transition_eme(lead(nA, nA)...; gap = 0.3, lam = l, nmodes = 8).T for l in PIC_OBAND]
    f = pic_transition([nA], [nA]; gap = 0.3, h = 0.04, settle = 1.5)
    @test maximum(abs.(e .- f.T[:, 1])) < 0.01 && f.residual < 1e-3 && all(>(0.98), f.T[:, 1])
    nS = collect(range(3.0, 1.8; length = 12)); nN = fill(nh, 12)
    e2 = [pic_transition_eme(lead(nS, nN)...; tA = 0.22, gap = 0.2, lam = l, nmodes = 8).T for l in PIC_OBAND]
    f2 = pic_transition([nS], [nN]; tA = 0.22, gap = 0.2, h = 0.04, settle = 1.5)
    @test maximum(abs.(e2 .- f2.T[:, 1])) < 0.015                          # the exit monitor must fit its own phase step (unequal guides)
    @test all(f2.T[:, 1] .+ f2.R[:, 1] .<= 1.001)
    golden("pictrans", "fdtd_si_sin_T_1311" => f2.T[3, 1]; rtol = 1e-5)
    @test_throws ArgumentError pic_transition([nA, fill(1.8, 10)], [nA, nA])   # members need the same port indices
end

@testset "pictrans: tip modes and facet overlap" begin
    lam = 1.311
    m = pic_tip_mode(1.0, 0.4; n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = lam, h = 0.05, half = 3.0)
    ns = pic_slab_mode(PIC_N_SIN, PIC_N_SIO2, 0.4, lam; pol = :E).neff
    @test m.neff ≈ pic_slab_mode(ns, PIC_N_SIO2, 1.0, lam; pol = :E).neff atol = 0.01      # effective-index method (scalar)
    @test m.nodeless && m.residual < 1e-8 && PIC_N_SIO2 < m.neff < ns
    @test m.E ≈ reverse(m.E; dims = 1) rtol = 1e-6
    @test m.E ≈ reverse(m.E; dims = 2) rtol = 1e-6
    # overlap: 1 for the mode with itself in the Gaussian limit; a Gaussian field recovers its own diameter
    g = (E = [exp(-(x^2 + y^2) / 0.5^2) for x in m.xs, y in m.ys], xs = m.xs, ys = m.ys)
    @test pic_gauss_overlap(g, 1.0) ≈ 1 atol = 1e-9
    @test pic_gauss_overlap(g, 2.0) ≈ (2 * 0.5 * 1.0 / (0.5^2 + 1.0^2))^2 rtol = 1e-3      # two Gaussians, radii 0.5 and 1
    @test pic_gauss_overlap(g, 1.0; dy = 0.5) ≈ exp(-2 * 0.5^2 / (0.5^2 + 0.5^2)) rtol = 1e-3   # offset d: power falls as exp(-2 d^2 / (a^2 + b^2))
    @test 0 < pic_gauss_overlap(m, 2.0) < 1
    # a narrow tip spreads the mode; two tips make it rounder and fit a 2 um fibre mode better than one
    t1 = pic_tip_mode(0.17, 0.4; n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = lam, h = 0.08, half = 6.0)
    t2 = pic_tip_mode([(-0.35, 0.14), (0.35, 0.14)], 0.4; n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = lam, h = 0.08, half = 6.0)
    @test t1.mfd_x > 2 * m.mfd_x && t1.nodeless && t2.nodeless && t1.neff < 1.48
    @test pic_gauss_overlap(t2, 2.0) > pic_gauss_overlap(t1, 2.0) + 0.02
    @test_throws ArgumentError pic_tip_mode([(0.0, 0.3), (0.2, 0.3)], 0.4; n_core = PIC_N_SIN, n_clad = PIC_N_SIO2, lam = lam)
    @test pic_fresnel(1.0, 1.5) ≈ 0.96 && pic_fresnel(1.45, 1.45) == 1
    golden("pictrans", "two_tip_overlap_2um_h08" => pic_gauss_overlap(t2, 2.0), "two_tip_neff_h08" => t2.neff; rtol = 1e-6)
end
