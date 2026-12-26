# Hexagonal Sinai billiard (src/billiard.jl). References: exact geometry (Santalo's mean path, the closed free orbits), DynamicalBilliards.jl
# (test/fixtures/billiard_dynamicalbilliards.toml, written by julia/BilliardRef/reference.jl), the worked examples of NIST SP 800-22 rev. 1a, the table
# of Rakic's metal fits on refractiveindex.info, Fresnel by hand, exact quantiles of the exponential law.
using Random, Statistics, FFTW, SpecialFunctions
addon("billiard.jl")
const BL_REF = TOML.parsefile(joinpath(TEST_ROOT, "fixtures", "billiard_dynamicalbilliards.toml"))
bl_go(t, S, n) = (o = [S]; for _ in 1:n; push!(o, bl_next(t, o[end]...)[1:5]); end; o)

@testset "billiard: table and one flight" begin
    t = bl_regular(6, 0.4); @test t.area ≈ 3sqrt(3) / 2 && t.per ≈ 6 && all(≈(sqrt(3) / 2), t.d)
    @test bl_regular(4, 0.1).area ≈ 1 && bl_regular(3, 0.1).area ≈ sqrt(3) / 4
    for v in BL_REF["vertices"]; @test any(i -> hypot(t.vx[i] - v[1], t.vy[i] - v[2]) < 1e-12, 1:6); end                       # same orientation as the reference
    x, y, vx, vy, w, τ, c = bl_next(t, 0.0, -sqrt(3) / 2, 0.0, 1.0, 1); @test (x, y, vx, vy, w, τ, c) == (0.0, -0.4, 0.0, -1.0, 0, sqrt(3) / 2 - 0.4, 1.0)
    x, y, vx, vy, w = bl_next(t, 0.45, -sqrt(3) / 2, 0.0, 1.0, 1); @test w == 4 && y ≈ sqrt(3) / 2 && vy ≈ -1                       # passes beside the disc
    @test_throws ArgumentError bl_regular(6, 0.9); @test_throws ArgumentError BLTable([(0, 1), (1, 0), (0, 0), (-1, -1)], 0.0); @test_throws ArgumentError bl_free_orbits(5)
    g = Xoshiro(2); for _ in 1:200; u, p = rand(g), 2rand(g) - 1; a, b = bl_birkhoff(t, bl_state(t, u, p)); @test abs(a - u) < 1e-14 && abs(b - p) < 1e-14; end
end

@testset "billiard: orbits against DynamicalBilliards.jl" begin
    for o in BL_REF["orbits"]
        t = bl_regular(6, o["r"]); x, y, φ = o["start"]; S = (x, y, cos(φ), sin(φ), -1); e = 1e-12
        for i in 2:length(o["t"]); q = bl_next(t, S...); S = q[1:5]; e = min(e * 30, 1e-3); @test abs(q[6] - o["t"][i]) < e && hypot(q[1] - o["x"][i], q[2] - o["y"][i]) < e; end      # rounding errors grow by e^λ per hit
    end
end

@testset "billiard: reversible, area preserving" begin
    for r in (0.0, 0.4, 0.76); t = bl_regular(6, r); g = Xoshiro(4)
        for _ in 1:20
            S = bl_start(t, g); o = bl_go(t, S, 8); L = o[end] 
            B = (L[1], L[2], -o[end-1][3], -o[end-1][4], L[5]); for i in 7:-1:1; B = bl_next(t, B...)[1:5]; end; @test hypot(B[1] - o[2][1], B[2] - o[2][2]) < 1e-6
            u, p = rand(g), 1.8rand(g) - 0.9; h = 1e-6; f(a, b) = collect(bl_wall_map(t, a, b)); J = [(f(u + h, p) - f(u - h, p)) (f(u, p + h) - f(u, p - h))] ./ 2h; maximum(abs, J) < 300 && @test abs(abs(J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]) - 1) < 1e-3
        end
    end
end

@testset "billiard: Lyapunov exponent, mean path" begin
    let t = bl_regular(6, 0.76), S = bl_start(t, Xoshiro(1)); for _ in 1:10^6; S = bl_next(t, S...)[1:5]; end; @test abs(hypot(S[3], S[4]) - 1) < 5e-15; end          # the speed stays 1
    for (i, r) in enumerate(BL_REF["r"]); t = bl_regular(6, r); q = bl_lyapunov(t, 4 * 10^6)
        @test abs(q.len - BL_REF["len"][i]) < 4 * BL_REF["len_err"][i] + 0.003 && abs(q.path / bl_mean_path(t) - 1) < 1.5e-3 && q.col ≈ q.len * q.path
        @test abs(q.disc / (4 * 10^6) - 2π * r / (6 + 2π * r)) < 1.5e-3                                                # collisions fall on the boundary in proportion to length
    end
    @test bl_lyapunov(bl_regular(6, 0.0), 10^6).len < 2e-5                                                              # no disc: growth is linear, not exponential
    # tangent map against two orbits 1e-9 apart
    t = bl_regular(6, 0.76); S = bl_state(t, 0.03, 0.2); T = (S[1], S[2], cos(atan(S[4], S[3]) + 1e-9), sin(atan(S[4], S[3]) + 1e-9), S[5]); q = 0.0; a = 1.0
    for _ in 1:8; x, y, vx, vy, w, τ, c = bl_next(t, S...); q += τ * a; w == 0 && (a += 2q / (t.r * c)); q, a = -q, -a; S = (x, y, vx, vy, w); T = bl_next(t, T...)[1:5]; @test T[5] == w; end
    @test abs(S[3] * T[4] - S[4] * T[3]) ≈ abs(a) * 1e-9 rtol = 1e-4
end

@testset "billiard: when every orbit meets the disc" begin
    @test 0.75 - 1.1 * 0.5 / 500 / 2 < bl_free_orbits(6; kmax = 6, m = 500).d <= 0.75 + 1e-12                              # 3/4, up to the spacing of the starts
    @test bl_free_orbits(4; kmax = 6, m = 500).d ≈ 0.499 atol = 1e-12; @test bl_free_orbits(3; kmax = 6, m = 500).d ≈ (1 / 3 - 1 / 1000) * sqrt(3) / 2 atol = 1e-12      # inradius less the start spacing: never closed
    @test all(S -> S[5] != 0, bl_go(bl_regular(6, 0.7499), bl_state(bl_regular(6, 0.7499), 1 / 12, sqrt(3) / 2), 60)[1:end])
    @test bl_go(bl_regular(6, 0.7501), bl_state(bl_regular(6, 0.7501), 1 / 12, sqrt(3) / 2), 1)[2][5] == 0
    c = bl_runs(bl_regular(6, 0.76), 10^6); @test sum(c) == 10^6 && findlast(>(0), c) - 1 == 3
    c = bl_runs(bl_regular(6, 0.4), 10^6); f(k) = sum(c[k+2:end]); @test 3.0 < f(8) / f(16) < 6.0 && 3.0 < f(16) / f(32) < 6.0                 # tail k^-2
end

@testset "billiard: numbers, cycles, prediction, memory" begin
    @test bl_bits([0.5, 0.25 + 1 / 16], 4) == Bool[1, 0, 0, 0, 0, 1, 0, 1] && bl_bits([0.5 + 1 / 16 + 1 / 32], 2; drop = 3) == Bool[1, 1]
    t = bl_regular(6, 0.76); s = bl_sequence(t, 0.1, 0.2, 40); @test s[4:4:40] == bl_sequence(t, 0.1, 0.2, 10; every = 4) && s[1] == bl_wall_map(t, 0.1, 0.2)[1]
    M = 1 << 6; f((i, j)) = ((u, p) = bl_wall_map(t, (i + 0.5) / M, 2(j + 0.5) / M - 1); (min(floor(Int, u * M), M - 1), clamp(floor(Int, (p + 1) / 2 * M), 0, M - 1)))
    for sd in 1:5; g = Xoshiro(sd); x = (rand(g, 0:M-1), rand(g, 0:M-1)); seen = Dict{Any, Int}(); n = 0; while !haskey(seen, x); seen[x] = n; x = f(x); n += 1; end; q = bl_orbit_length(t, 6; rng = Xoshiro(sd)); @test (q.tail, q.cycle) == (seen[x], n - seen[x]); end
    @test 0.4 < mean(sum(bl_orbit_length(t, 12; rng = Xoshiro(i))) for i in 1:40) / 2^12 < 2.5                             # of the order of sqrt(number of states)
    a, b = bl_predict(t, 16; trials = 801), bl_predict(t, 40; trials = 801); L = bl_lyapunov(t, 10^6); @test (b - a) / 24 ≈ log(2) / (L.col * 10^6 / (10^6 - L.disc)) rtol = 0.12     # known bits / entropy
    p, u = bl_memory(t, 10^6, [0, 1, 8, 200]); @test p[1] ≈ 1 atol = 0.01; @test u[1] ≈ 1 atol = 0.02; @test abs(p[3]) < 0.01; @test 0.10 < u[3] < 0.21; @test abs(u[4]) < 0.02
    h = bl_corner_share(t, 0.071; n = 200_000); @test sum(h) ≈ 1 && abs(h[2] - h[6]) < 0.006 && h[1] > 0.33 && h[4] < 0.09; @test all(<(0.012), abs.(bl_corner_share(t, 0.002; n = 100_000) .- 1 / 6))      # 500 collisions, corner memory of 5: excess below 1 %
end

@testset "billiard: NIST SP 800-22 worked examples" begin
    b(s) = [c == '1' for c in s]
    @test bl_frequency(b("1011010101")) ≈ 0.527089 atol = 1e-6; @test bl_block(b("0110011010"), 3) ≈ 0.801252 atol = 1e-6; @test bl_runs_test(b("1001101011")) ≈ 0.147232 atol = 1e-6
    @test bl_cusum(b("1011010111")) ≈ 0.4116588 atol = 1e-6; @test all(isapprox.(bl_serial(b("0011011101"), 3), (0.808792, 0.670320); atol = 1e-6)); @test bl_apen(b("0100110101"), 3) ≈ 0.261961 atol = 1e-6
    @test bl_dft(b("1001010011"), fft) ≈ 0.468160 atol = 1e-6                                                             # rev. 1a: 0.95 n / 2 below the 95 % level, variance n 0.95 0.05 / 4
    x = rand(Xoshiro(3), Bool, 500); @test bl_cusum(.!x) ≈ bl_cusum(x) && bl_cusum(falses(100)) < 1e-10                          # the excursion counts in both directions
    g = Xoshiro(6); for _ in 1:100                                                                                        # the 95 % level is sqrt(n ln 20), not sqrt(3 n) as first printed
        x = rand(g, Bool, 1024); m = abs.(fft(2.0 .* x .- 1))[1:512]; @test bl_dft(x, fft) ≈ erfc(abs(sum(m .^ 2 .< 1024 * log(20)) - 486.4) / sqrt(1024 * 0.95 * 0.05 / 4) / sqrt(2)); end
    e = b("11001100000101010110110001001100111000000000001001001101010100010001001111010110100000001101011111001100111001101101100010110010")
    @test bl_longest(e) ≈ 0.180609 atol = 2e-5
    g = Xoshiro(9); P = [collect(bl_sts(rand(g, Bool, 2^14); fft)) for _ in 1:60]; @test all(j -> count(p -> p[j] >= 0.01, P) >= 55, 1:9)                       # a good generator passes
    t = bl_regular(6, 0.76); @test minimum(bl_sts(bl_bits(bl_sequence(t, 0.1, 0.2, 2^12), 8); fft)) < 1e-6; @test minimum(bl_sts(bl_bits(bl_sequence(t, 0.1, 0.2, 2^12; every = 8), 8; drop = 8); fft)) > 1e-4
end

@testset "billiard: light" begin
    @test abs(bl_metal_n(:Al, 1.5536) - (1.5399 + 15.368im)) < 2e-3 && abs(bl_metal_n(:Al, 0.94405) - (1.7052 + 8.6466im)) < 2e-3          # refractiveindex.info, Rakic-LD
    @test abs(bl_metal_n(:Cu, 1.5520) - (0.47077 + 10.467im)) < 2e-3 && abs(bl_metal_n(:Cu, 0.94719) - (0.24487 + 6.0836im)) < 2e-3
    @test bl_fresnel(1.0, 1.5, 0.0, :E) ≈ 0.04 && bl_fresnel(1.0, 1.5, atan(1.5), :H) < 1e-30 && bl_fresnel(1.5, 1.0, 0.8, :E) ≈ 1
    @test 1 - bl_reflect(2.0, 1.0, :E) ≈ sum((1 - bl_fresnel(2.0, 1.0, asin(s), :E)) * 1e-4 for s in 5e-5:1e-4:0.5) rtol = 1e-3                     # only rays below the critical angle leak
    t = bl_regular(6, 0.76); q = bl_scales(; a = 30.0, t, n = 1.6, ng = 2.0, lam = 1.55, R = 0.98, w = 16.0, lyap = 2.4, dn = 2.45e-5); B = 30 * (6 + 2π * 0.76)
    @test q.bounces ≈ 1 / (0.02 + 16 / B) && q.port ≈ (16 / B) * q.bounces && q.dnu_GHz * q.tau_ps ≈ 1e3 / 2π && q.Q ≈ 2π * 299.792458 / 1.55 * q.tau_ps && q.tau_ps ≈ 30 * bl_mean_path(t) * q.bounces * 2 / 299.792458
    @test q.dT ≈ q.dnu_GHz / (299792.458 / 1.55 * 2.45e-5 / 2.0) && q.gap ≈ 30 * (sqrt(3) / 2 - 0.76) && q.channels ≈ 16 / (1.55 / 3.2)
    k(l) = 2π * 1.6 / l; N(l) = q.area * k(l)^2 / 4π - B * k(l) / 4π; @test q.modes ≈ N(1.55); dl = 1e-4; @test q.spacing_GHz ≈ (299792.458 * 2dl / 1.55^2) / ((q.area * (k(1.55 - dl)^2 - k(1.55 + dl)^2)) / 4π) * 2.0^-1 * 1.6 rtol = 1e-3      # Weyl's leading term, group index
end

@testset "billiard: APSK" begin
    @test bl_apsk_rings(2) ≈ [sqrt(log(2))] && [1 - exp(-x^2) for x in bl_apsk_rings(4)] ≈ [0.25, 0.5, 0.75]
    @test bl_apsk(0.5cis(0.1), 2, 8) == 0 && bl_apsk(0.9cis(0.1), 2, 8) == 8 && bl_apsk(0.9cis(-0.1), 2, 8) == 15
    g = Xoshiro(1); h = zeros(16); for _ in 1:160_000; h[bl_apsk(complex(randn(g), randn(g)) / sqrt(2), 2, 8)+1] += 1; end; @test bl_igamc(7.5, sum((h .- 1e4) .^ 2) / 1e4 / 2) > 1e-3
    a, b = bl_apsk_error(1e3, 2, 8), bl_apsk_error(1e5, 2, 8); @test a / b ≈ 10 rtol = 0.15; @test 0.045 < a < 0.062                                  # boundary crossings: proportional to the noise amplitude
end
