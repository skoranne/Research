# The whole NIST SP 800-22 suite (src/billiard_nist.jl). References: the worked examples of the document (sections 2.5 - 2.15) and its appendix B, p-values for the
# first 1 000 000 binary digits of pi and e. Golden values: test/golden/billiard_nist.toml (all 188 p-values for e are pinned through their sums and extremes).
# Two notes on the document: its results for the overlapping template and the linear complexity were made with older class probabilities (passed in below), and
# its small example 2.8.4 counts "11" twice in 0010110100, where it stands once.
using Random, FFTW, SpecialFunctions
addon("billiard.jl"); addon("billiard_nist.jl")

@testset "SP 800-22: small worked examples" begin
    b(s) = [c == '1' for c in s]
    @test length(bl_templates(9)) == 148 && length(bl_templates(3)) == 4 && first(bl_templates(9)) == 1
    @test all(isapprox.(bl_rank_law(32), (0.2888, 0.5776, 0.1336); atol = 5e-5))
    @test bl_nonoverlap(b("10100100101110010110"); m = 3, N = 2, T = [1])[1] ≈ 0.344154 atol = 1e-6
    @test bl_maurer(b("01011010011101010111"); L = 2, Q = 4, c = false) ≈ 0.767189 atol = 1e-6
    @test bl_register(b("1101011110001"), 0, 13) == 4
    x = bl_excursions(b("0110110101")); @test x.J == 3 && isapprox(x.a[5], 0.502529; atol = 1e-4) && isapprox(x.b[10], 0.683091; atol = 1e-6)
    q = (0.324652, 0.182617, 0.142670, 0.106645, 0.077147, 0.166269); v = [0, 2, 0, 1, 1, 1]        # 5, 1, 3, 4, 1 occurrences
    @test bl_overlap(b("10111011110010110100011100101110111110000101101001"); m = 2, M = 10, q) ≈ bl_igamc(2.5, sum((v .- 5 .* q) .^ 2 ./ (5 .* q)) / 2)
end

@testset "SP 800-22: appendix B, 10^6 digits of e and pi" begin
    old = (0.367879, 0.183940, 0.137955, 0.099634, 0.069935, 0.140656); lc = (0.01047, 0.03125, 0.125, 0.5, 0.25, 0.0625, 0.020833)
    R = Dict("e" => (() -> exp(big(1)), [0.953749, 0.211072, 0.669887, 0.724266, 0.561917, 0.718945, 0.306156, 0.847187, 0.078790, 0.282568, 0.700073, 0.786868, 0.826009, 0.766182], 0.110434, 0.826335),
             "pi" => (() -> BigFloat(π), [0.578211, 0.380615, 0.628308, 0.663369, 0.419268, 0.024390, 0.083553, 0.010186, 0.165757, 0.669012, 0.361595, 0.844143, 0.760966, 0.143005], 0.296897, 0.255475))
    for (n, (f, ref, ov, li)) in R
        e = bl_digits(f, 10^6); s = bl_suite(e; fft); got = [s[1][1], s[2][1], s[3]..., s[4][1], s[5][1], s[6][1], s[7][1], s[8][1], s[10][1], s[11][1], s[12][5], s[13][9], s[14][1]]
        for (a, b) in zip(got, ref); @test a ≈ b atol = 1.5e-6; end; @test bl_overlap(e; q = old) ≈ ov atol = 4e-5; @test bl_complexity(e; q = lc) ≈ li atol = 1.5e-6; @test sum(length, s) == 188
        golden("billiard_nist", "$(n)_sum" => sum(sum, s), "$(n)_min" => minimum(minimum.(s)), "$(n)_nonoverlap_sum" => sum(s[8]), "$(n)_overlap" => s[9][1], "$(n)_complexity" => s[15][1]; rtol = 1e-9)
        n == "e" && (@test bl_complexity(e; M = 1000) ≈ 0.845406 atol = 1e-3; @test bl_rank_test(e[1:100_000]) ≈ 0.532069 atol = 1e-6; @test bl_excursions(e).J == 1490)
        n == "e" && @test all(isapprox.(s[12][1:4], [0.573306, 0.197996, 0.164011, 0.007779]; atol = 1.5e-6))
    end
end

@testset "SP 800-22: decision rules, generator" begin
    @test bl_need(1000) == 981 && bl_need(100) == 97                                                                      # NIST: 0.9805607 of 1000 strings
    @test bl_uniform((0.5:99.5) ./ 100) ≈ 1 && bl_uniform(fill(0.3, 100)) < 1e-100
    t = bl_regular(6, 0.76); e = collect(bl_bits(bl_sequence(t, 0.1234, 0.2, 125_000), 8; drop = 8)); s = bl_suite(e; fft); @test minimum(minimum(x; init = 1.0) for x in s) > 1e-5
    r = collect(bl_bits(bl_sequence(t, 0.1234, 0.2, 125_000), 8)); @test minimum(minimum(x; init = 1.0) for x in bl_suite(r; fft)) < 1e-10                          # raw positions fail
end
