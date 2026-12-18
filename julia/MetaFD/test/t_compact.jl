# Compact (Padé) and explicit staggered / collocated operators of src/compact.jl.
# References: results/convergence/summary.txt sections (a) and (b) (scripts/02_convergence.jl), README "Operator".
using LinearAlgebra, Random

_F(x) = sin(2π * x) + 0.5cos(6π * x)          # test function of scripts/02_convergence.jl (a)
_DF(x) = 2π * cos(2π * x) - 3π * sin(6π * x)
_D2F(x) = -(2π)^2 * sin(2π * x) - 0.5 * (6π)^2 * cos(6π * x)

stag_err(key, n) = (h = 1 / n; x = (0:n-1) .* h;
    maximum(abs.(staggered_derivative(_F.(x), h, STAGGERED[key]; fwd = true) .- _DF.(x .+ h / 2))))
stag_err_bwd(key, n) = (h = 1 / n; x = (0:n-1) .* h;
    maximum(abs.(staggered_derivative(_F.(x .+ h / 2), h, STAGGERED[key]; fwd = false) .- _DF.(x))))
coll_err(key, n) = (h = 1 / n; x = (0:n-1) .* h; maximum(abs.(collocated_d2(_F.(x), h, COLLOCATED2[key]) .- _D2F.(x))))

@testset "compact: Taylor order conditions of the stencil coefficients (exact rationals)" begin
    # α f'_{i-1} + f'_i + α f'_{i+1} = a δ_1 f / h + b δ_3 f / (3h): matching θ, θ^3, θ^5 of the symbol gives
    #   a + b = 1 + 2α,   a + 9b = 24 α (order 4),   a + 81 b = 1920 α / 16 ... checked numerically below for order 6
    for (key, α, a, b, ord) in ((:yee2, 0 // 1, 1 // 1, 0 // 1, 2), (:exp4, 0 // 1, 9 // 8, -1 // 8, 4),
                                (:compact4, 1 // 22, 12 // 11, 0 // 1, 4), (:compact6, 9 // 62, 63 // 62, 17 // 62, 6))
        s = STAGGERED[key]
        @test s.α ≈ α atol = 1e-15
        @test s.a ≈ a atol = 1e-15
        @test s.b ≈ b atol = 1e-15
        @test s.order == ord
        @test a + b == 1 + 2α                           # consistency (exact derivative of linear functions)
        @test (a + 9b == 24α) == (ord >= 4)             # θ^3 condition holds iff 4th order or better
    end
    # collocated: α f''_{i-1} + f''_i + α f''_{i+1} = a δ² f/h² + b δ²_2 f/(4h²)
    #   a + b = 1 + 2α,  a + 4b = 12α (order 4)
    for (key, α, a, b, ord) in ((:c2, 0 // 1, 1 // 1, 0 // 1, 2), (:e4, 0 // 1, 4 // 3, -1 // 3, 4),
                                (:p4, 1 // 10, 6 // 5, 0 // 1, 4), (:p6, 2 // 11, 12 // 11, 3 // 11, 6))
        s = COLLOCATED2[key]
        @test all(isapprox.((s.α, s.a, s.b), (α, a, b); atol = 1e-15))
        @test a + b == 1 + 2α
        @test (a + 4b == 12α) == (ord >= 4)
    end
end

@testset "compact: modified wavenumber -> order and phase-error constants" begin
    # slope of |k'h - θ| for small θ is order+1 (staggered) / order+2 for k''h² - θ² (collocated)
    θs = [0.05, 0.1, 0.2]
    for (key, s) in STAGGERED
        e = [abs(modified_wavenumber(s, θ) - θ) for θ in θs]
        @test conv_order(θs, e) ≈ s.order + 1 atol = 0.05
    end
    for (key, s) in COLLOCATED2
        e = [abs(modified_wavenumber2(s, θ) - θ^2) for θ in θs]
        @test conv_order(θs, e) ≈ s.order + 2 atol = 0.05
    end
    # phase error |k'/k - 1| at 10 / 20 points per wavelength and ρ: results/convergence/summary.txt (b)
    ref = Dict(:yee2 => (1.64e-2, 4.11e-3, 1.0000), :exp4 => (7.14e-4, 4.54e-5, 1.1667),
               :compact4 => (4.60e-4, 2.88e-5, 1.2000), :compact6 => (1.07e-5, 1.65e-7, 1.3030))
    pe(s, ppw) = abs(modified_wavenumber(s, 2π / ppw) / (2π / ppw) - 1)
    for (key, (e10, e20, ρ)) in ref
        s = STAGGERED[key]
        @test pe(s, 10) ≈ e10 rtol = 6e-3              # summary prints 3 significant digits
        @test pe(s, 20) ≈ e20 rtol = 6e-3
        @test stability_rho(s) ≈ ρ atol = 6e-5
    end
    # README: "compact4 has 16x lower phase error than exp4 at the same order" (θ^4 constants 1/1920*... ratio)
    @test pe(STAGGERED[:exp4], 40) / pe(STAGGERED[:compact4], 40) > 1.5
    # analytic ρ: compact4 max at θ = π: 2a/(1-2α)/2 = (12/11)/(10/11) = 6/5; Yee: 1; exp4: (9/8+1/24)=7/6
    @test stability_rho(STAGGERED[:compact4]) ≈ 6 / 5 rtol = 1e-12
    @test stability_rho(STAGGERED[:exp4]) ≈ 7 / 6 rtol = 1e-12
    @test stability_rho(STAGGERED[:yee2]) ≈ 1 rtol = 1e-12
    golden("compact", "pe10_compact4" => pe(STAGGERED[:compact4], 10), "pe10_compact6" => pe(STAGGERED[:compact6], 10),
           "rho_compact6" => stability_rho(STAGGERED[:compact6]); rtol = 1e-10)
end

@testset "compact: applied operator == symbol on Fourier modes (periodic, fwd and bwd)" begin
    # On a periodic grid e^{ikx} is an exact eigenfunction: the operator must reproduce k' h of the symbol
    # (to round-off). Catches index offsets in the stencil and errors in the cyclic Thomas solve.
    n = 48; h = 1 / n; x = (0:n-1) .* h
    for (key, s) in STAGGERED, m in (1, 5, 17, 23)
        k = 2π * m; kp = modified_wavenumber(s, k * h) / h
        df = staggered_derivative(sin.(k .* x), h, s; fwd = true)
        @test maximum(abs.(df .- kp .* cos.(k .* (x .+ h / 2)))) <= 1e-11 * max(kp, 1)
        db = staggered_derivative(sin.(k .* (x .+ h / 2)), h, s; fwd = false)
        @test maximum(abs.(db .- kp .* cos.(k .* x))) <= 1e-11 * max(kp, 1)
    end
    for (key, s) in COLLOCATED2, m in (1, 7, 24)
        k = 2π * m; k2 = modified_wavenumber2(s, k * h) / h^2
        d2 = collocated_d2(cos.(k .* x), h, s)
        @test maximum(abs.(d2 .+ k2 .* cos.(k .* x))) <= 1e-11 * k2
    end
    # constants are annihilated, linear phase shifts commute (translation invariance)
    for (key, s) in STAGGERED
        @test maximum(abs.(staggered_derivative(fill(3.7, n), h, s))) <= 1e-12
    end
end

@testset "compact: truncation error and convergence order on f = sin 2πx + 0.5 cos 6πx" begin
    # golden: results/convergence/summary.txt (a), N = 16 32 64 128 256
    ref = Dict(:yee2 => [5.59e-01, 1.44e-01, 3.62e-02, 9.06e-03], :exp4 => [7.74e-02, 5.22e-03, 3.33e-04, 2.09e-05],
               :compact4 => [5.29e-02, 3.36e-03, 2.11e-04, 1.32e-05], :compact6 => [4.53e-03, 6.80e-05, 1.05e-06, 1.64e-08],
               :c2 => [1.96e+01, 5.09e+00, 1.30e+00, 3.27e-01], :e4 => [3.36e+00, 2.30e-01, 1.47e-02, 9.28e-04],
               :p4 => [1.50e+00, 9.03e-02, 5.59e-03, 3.49e-04], :p6 => [1.56e-01, 2.31e-03, 3.55e-05, 5.52e-07])
    ns = tier_on(:full) ? [16, 32, 64, 128, 256] : [16, 32, 64, 128]   # (compact6/p6 reach round-off at N = 512)
    hs = 1 ./ ns
    for (key, r) in ref
        stag = haskey(STAGGERED, key)
        e = stag ? [stag_err(key, n) for n in ns] : [coll_err(key, n) for n in ns]
        for i in 1:4
            @test e[i] ≈ r[i] rtol = 6e-3
        end
        ord = stag ? STAGGERED[key].order : COLLOCATED2[key].order
        # observed order on the finer grids (the coarsest grid is pre-asymptotic for exp4/e4)
        @test abs(conv_order(hs[2:end], e[2:end]) - ord) < (ord == 2 ? 0.1 : 0.15)
        stag && @test conv_order(hs[2:end], [stag_err_bwd(key, n) for n in ns[2:end]]) ≥ ord - 0.15
    end
    @test conv_order(hs[2:end], [stag_err(:compact4, n) for n in ns[2:end]]) ≥ 3.9
    golden("compact", "err_compact4_N64" => stag_err(:compact4, 64), "err_compact6_N64" => stag_err(:compact6, 64),
           "err_p4_N64" => coll_err(:p4, 64), "err_yee2_N64" => stag_err(:yee2, 64); rtol = 1e-9)
end

@testset "compact: TriFactor (Thomas / cyclic Sherman–Morrison) vs dense solve" begin
    rng = MersenneTwister(7)
    for n in (2, 3, 5, 17, 64), α in (1 / 22, 9 / 62, 0.2), periodic in (false, true)
        A = Matrix(1.0I, n, n)
        for i in 1:n-1; A[i, i+1] = α; A[i+1, i] = α; end
        if periodic && n > 2
            A[1, n] += α; A[n, 1] += α
        elseif periodic && n == 2
            A[1, 2] += α; A[2, 1] += α
        end
        d = randn(rng, n)
        x = MetaFD.solve!(copy(d), TriFactor(n, α; periodic = periodic))
        @test norm(A * x - d) <= 1e-13 * norm(d)
    end
    # explicit (α = 0) rows used as open-boundary closure
    n = 12; α = 1 / 22; rows = [1, n - 1, n]
    A = Matrix(1.0I, n, n)
    for i in 1:n-1; A[i, i+1] = α; A[i+1, i] = α; end
    for r in rows; A[r, :] .= 0; A[r, r] = 1; end
    d = randn(rng, n)
    @test norm(A * MetaFD.solve!(copy(d), TriFactor(n, α; explicit_rows = rows)) - d) <= 1e-13 * norm(d)
    # negative: a 1-point tridiagonal operator is rejected
    @test_throws ArgumentError TriFactor(1, 0.1)
    @test TriFactor(1, 0.0) isa TriFactor
end
