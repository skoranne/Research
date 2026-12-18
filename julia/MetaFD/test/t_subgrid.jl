# 1D energy-conserving space–time subgridding (add-on src/subgrid1d.jl).
# References: results/subgrid/summary.txt (scripts/50_subgrid.jl) sections 0–5; README "subgrid1d.jl".
addon("subgrid1d.jl")
using .SubGrid1D
using LinearAlgebra, Random
include(joinpath(@__DIR__, "lib_subgrid.jl"))

@testset "subgrid: SBP identity (D_b = -M_E^{-1} D_f^T M_H + traces) and block CFL factors ρ_eff" begin
    rng = MersenneTwister(3)
    for s in (:yee2, :compact4), nexp in (0, 2), eps in (1.0, 2.5)
        b = SGBlock(40, 0.07, 1.0; scheme = s, nexp = nexp, eps = eps)
        E = randn(rng, 41); H = randn(rng, 40)
        g = SubGrid1D.dfwd!(zeros(40), b, E)
        r = SubGrid1D.dbwd_raw!(zeros(41), b, H)
        # (D_b H, E)_{M_E} + (H, D_f E)_{M_H} = 0 with zero interface fields (mass-free form: r·E + h H·D_f E)
        @test abs(dot(r, E) + b.h * dot(H, g)) < 1e-12 * (norm(r) * norm(E) + b.h * norm(H) * norm(g))
        # D_f annihilates constants, and A (the Padé matrix) has row sums a: D_f of a linear function is exact
        @test maximum(abs.(SubGrid1D.dfwd!(zeros(40), b, fill(2.0, 41)))) < 1e-12
        x = xE(b)
        @test maximum(abs.(SubGrid1D.dfwd!(zeros(40), b, 3 .* x .+ 1) .- 3)) < 1e-11
    end
    # summary section 0
    ref = [(:yee2, 50, 1.000000, 0.999507, 1.000000), (:yee2, 200, 1.000000, 0.999969, 1.000000),
           (:compact4, 50, 1.199246, 1.199171, 1.199056), (:compact4, 200, 1.199949, 1.199948, 1.199947)]
    for (s, N, a, b, c) in ref
        @test rho_eff(s, N) ≈ a atol = 6e-7
        @test rho_eff(s, N; pecL = true, pecR = true) ≈ b atol = 6e-7
        @test rho_eff(s, N; nexp = 2) ≈ c atol = 6e-7
    end
    golden("subgrid", "rho_compact4_N50" => rho_eff(:compact4, 50); rtol = 1e-10)
end

@testset "subgrid: compact4 block derivative is 4th order in the interior" begin
    f(x) = sin(2.3x + 0.4); df(x) = 2.3cos(2.3x + 0.4)
    Ns = [40, 80, 160]; e = Float64[]
    for N in Ns
        b = SGBlock(N, 4.0 / N, 0.0; scheme = :compact4)
        g = SubGrid1D.dfwd!(zeros(N), b, f.(xE(b)))
        ii = 15:N-14                                  # boundary-closure error decays like (α/(1+2α))^k
        push!(e, maximum(abs.(g[ii] .- df.(xH(b)[ii]))))
    end
    @test conv_order(4 ./ Ns, e) ≥ 3.8
end

@testset "subgrid: r = 1 split == uniform grid; exact energy conservation; CFL" begin
    # summary 1: identical scheme, round-off only (9.16e-16)
    P = sg_make_problem(:yee2, 0.1, 1, 0.9); U = sg_make_uniform(:yee2, 0.1, 0.9)
    sg_init!(P, 10, 1); sg_init!(U, 10, 1)
    for _ in 1:400; sg_step!(P); sg_step!(U); end
    @test maximum(abs.(vcat(P.L.E[1:end-1], P.F.E[1:end-1], P.R.E) .- U.B.E)) < 1e-14
    # summary 2: max|W^n - W^0|/W^0 ≤ 7.6e-14 over 1e5 coarse steps (fast tier: 4000 steps, pulse crosses both interfaces)
    ns = tier_on(:full) ? 100_000 : 4000
    for s in (:yee2, :compact4), r in (2, 3, 4), epsF in (1.0, 4.0)
        (tier_on(:full) || r != 3) || continue
        @test sg_energy_drift(s, r, epsF, ns) < 2e-13
    end
    # summary 3: bounded at ν ρ = 0.98 and 0.999; blow-up at 1.02 (step 68 yee2 / 75 compact4)
    for s in (:yee2, :compact4)
        mx, n = sg_cfl(s, 0.98, tier_on(:full) ? 20_000 : 2000)
        @test n == 0 && mx < 1.5
        mx, n = sg_cfl(s, 1.02, 2000)
        @test 0 < n < 200
    end
    @test sg_cfl(:yee2, 1.02, 2000)[2] == 68
    @test sg_cfl(:compact4, 1.02, 2000)[2] == 75
end

@testset "subgrid: interface reflection O((kh)^2) and convergence through the fine patch" begin
    # summary 4 (hc = 0.1, ν ρ = 0.9): |R(kh = 0.1)| yee2 r=2 3.60e-4, compact4 r=2 5.64e-4; slopes 2.02 / 2.00
    for (s, r, R01, p) in ((:yee2, 2, 3.60e-4, 2.02), (:compact4, 2, 5.64e-4, 2.00), (:yee2, 4, 1.46e-4, 2.01))
        R, slope = sg_reflection(s, 0.1, r, 0.9)
        @test R ≈ R01 rtol = 1.5e-2
        @test slope ≈ p atol = 0.006
    end
    # summary 5 (ν ρ = 0.9): L2 errors at hc = 0.2, 0.1, 0.05
    ref = Dict((:yee2, 2) => [3.70e-02, 8.87e-03, 2.18e-03], (:compact4, 2) => [9.71e-02, 2.51e-02, 6.32e-03],
               (:yee2, 0) => [5.76e-02, 1.40e-02, 3.44e-03])
    hs = [0.2, 0.1, 0.05]
    for ((s, r), e0) in ref
        e = [sg_conv_error(s, 0.9, r, hc) for hc in hs]
        @test all(isapprox.(e, e0; rtol = 6e-3))
        @test conv_order(hs, e) ≈ 2 atol = 0.08
    end
    golden("subgrid", "conv_compact4_r2_hc0.1" => sg_conv_error(:compact4, 0.9, 2, 0.1); rtol = 1e-9)
    if tier_on(:full)
        # summary 6: the alias condition: r = 4 at ν ρ = 0.75 > sin(π/4) loses the 2nd order (rates ~1)
        e = [sg_conv_error(:yee2, 0.75, 4, hc) for hc in [0.2, 0.1, 0.05, 0.025]]
        @test conv_order([0.2, 0.1, 0.05, 0.025], e) < 1.6
        e = [sg_conv_error(:yee2, 0.65, 4, hc) for hc in [0.2, 0.1, 0.05, 0.025]]
        @test conv_order([0.2, 0.1, 0.05, 0.025], e) ≈ 2 atol = 0.1
    end
end

@testset "subgrid: rejected inputs" begin
    @test_throws ErrorException SGBlock(10, 0.1, 0.0; scheme = :exp4)        # 5-point stencils unsupported
    @test_throws ErrorException SGBlock(10, 0.1, 0.0; scheme = :compact6)
    L = SGBlock(10, 0.1, 0.0; pecL = true); F = SGBlock(20, 0.05, 1.5); R = SGBlock(10, 0.1, 2.0; pecR = true)
    @test_throws AssertionError SGProblem(L, F, R, 2, 0.05)                   # blocks do not touch
end
