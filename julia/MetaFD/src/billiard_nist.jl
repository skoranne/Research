# The seven tests of NIST SP 800-22 rev. 1a that billiard.jl leaves out, and the whole suite in one call (add-on; include billiard.jl first).
# Checked in test/t_billiard_nist.jl against the document's own results for the first 1 000 000 binary digits of e and pi.
#   2.5 matrix rank, 2.7 non-overlapping templates (148), 2.8 overlapping template, 2.9 Maurer, 2.10 linear complexity, 2.14 and 2.15 random excursions
# Parameters are those of the NIST program: block frequency 128, templates of 9 bits (8 blocks), serial 16, approximate entropy 10, linear complexity 500.
using SpecialFunctions

"Matrix rank test, 32 x 32 matrices."
function bl_rank_test(e; M = 32)
    N = length(e) ÷ M^2; f = zeros(3); R = zeros(UInt32, M)
    for k in 0:N-1
        for i in 1:M; z = UInt32(0); for j in 1:M; z = z << 1 | e[k*M^2+(i-1)*M+j]; end; R[i] = z; end
        r = 0; for b in M-1:-1:0; p = findnext(x -> (x >> b) & 1 == 1, R, r + 1); p === nothing && continue; r += 1; R[r], R[p] = R[p], R[r]; for i in r+1:M; (R[i] >> b) & 1 == 1 && (R[i] ⊻= R[r]); end; end
        f[r == M ? 1 : r == M - 1 ? 2 : 3] += 1
    end
    q = bl_rank_law(M); exp(-sum((f .- N .* q) .^ 2 ./ (N .* q)) / 2)
end
"Share of random M x M bit matrices with rank M, M - 1 and less."
function bl_rank_law(M); g(r) = 2.0^(r * (2M - r) - M^2) * prod((1 - 2.0^(i - M))^2 / (1 - 2.0^(i - r)) for i in 0:r-1); a, b = g(M), g(M - 1); (a, b, 1 - a - b); end
"Templates of m bits that cannot overlap themselves, in increasing order (148 for m = 9)."
bl_templates(m) = [B for B in 0:2^m-1 if all(k -> B >> k != B & (1 << (m - k) - 1), 1:m-1)]
"Non-overlapping template test: one p-value for every template."
function bl_nonoverlap(e; m = 9, N = 8, T = bl_templates(m))
    M = length(e) ÷ N; id = zeros(Int, 2^m); id[T .+ 1] = eachindex(T); x = zeros(length(T)); μ = (M - m + 1) / 2^m; v = M * (1 / 2^m - (2m - 1) / 2.0^(2m)); W = zeros(Int, length(T)); last = zeros(Int, length(T))
    for b in 0:N-1
        fill!(W, 0); fill!(last, -m); z = 0
        for i in 1:M; z = (2z + e[b*M+i]) & (1 << m - 1); i >= m || continue; k = id[z+1]; k > 0 && i - last[k] >= m && (W[k] += 1; last[k] = i); end
        x .+= (W .- μ) .^ 2 ./ v
    end
    [bl_igamc(N / 2, q / 2) for q in x]
end
"Overlapping template of m ones, blocks of 1032 bits."
function bl_overlap(e; m = 9, M = 1032, q = (0.364091, 0.185659, 0.139381, 0.100571, 0.070432, 0.139865))
    N = length(e) ÷ M; v = zeros(6); for b in 0:N-1; c = 0; r = 0; for i in 1:M; r = e[b*M+i] ? r + 1 : 0; c += r >= m; end; v[min(c, 5)+1] += 1; end
    bl_igamc(5 / 2, sum((v .- N .* q) .^ 2 ./ (N .* q)) / 2)
end
const BL_MAURER = Dict(2 => (1.5374383, 1.338), 6 => (5.2177052, 2.954), 7 => (6.1962507, 3.125), 8 => (7.1836656, 3.238), 9 => (8.1764248, 3.311), 10 => (9.1723243, 3.356))
"Maurer's universal test. `c` = false leaves the finite-length factor out, as the short example of the document does."
function bl_maurer(e; L = (n = length(e); n >= 10342400 ? 10 : n >= 4654080 ? 9 : n >= 2068480 ? 8 : n >= 904960 ? 7 : 6), Q = 10 * 2^L, c = true)
    K = length(e) ÷ L - Q; T = zeros(Int, 2^L); s = 0.0; for i in 1:Q+K; z = 0; for j in 1:L; z = 2z + e[(i-1)*L+j]; end; i > Q && (s += log2(i - T[z+1])); T[z+1] = i; end
    m, v = BL_MAURER[L]; σ = c ? (0.7 - 0.8 / L + (4 + 32 / L) * K^(-3 / L) / 15) * sqrt(v / K) : sqrt(v); erfc(abs(s / K - m) / (sqrt(2) * σ))
end
"Length of the shortest shift register that makes the bits e[a+1 : a+M] (Berlekamp-Massey on 64-bit words)."
function bl_register(e, a, M)
    W = M ÷ 64 + 2; C = zeros(UInt64, W); B = zeros(UInt64, W); T = zeros(UInt64, W); S = zeros(UInt64, W); C[1] = B[1] = 1; L = 0; m = 1
    @inbounds for n in 1:M                                             # S holds the past bits, the latest in bit 0
        c = UInt64(0); for w in 1:W; x = S[w]; S[w] = x << 1 | c; c = x >> 63; end; S[1] |= UInt64(e[a+n])
        d = UInt64(0); for w in 1:W; d ⊻= C[w] & S[w]; end
        if isodd(count_ones(d))
            copyto!(T, C); q, r = divrem(m, 64); for w in W:-1:q+1; C[w] ⊻= B[w-q] << r | (r > 0 && w - q > 1 ? B[w-q-1] >> (64 - r) : UInt64(0)); end
            2L <= n - 1 ? (L = n - L; copyto!(B, T); m = 1) : (m += 1)
        else; m += 1; end
    end
    L
end
function bl_complexity(e; M = 500, q = (0.010417, 0.03125, 0.125, 0.5, 0.25, 0.0625, 0.020833))
    N = length(e) ÷ M; μ = M / 2 + (9 - (-1)^M) / 36 - (M / 3 + 2 / 9) / 2.0^M; v = zeros(7)
    for b in 0:N-1; t = (-1)^M * (bl_register(e, b * M, M) - μ) + 2 / 9; v[clamp(ceil(Int, t + 2.5) + 1, 1, 7)] += 1; end; bl_igamc(3.0, sum((v .- N .* q) .^ 2 ./ (N .* q)) / 2)
end
"Random excursions: p-values for the states -4 ... -1, 1 ... 4 and (variant) -9 ... -1, 1 ... 9, and the number J of cycles. The tests apply if J >= 500."
function bl_excursions(e)
    J = 0; s = 0; ν = zeros(6, 9); ξ = zeros(19); c = zeros(Int, 9); done() = (J += 1; for x in 1:9; ν[min(c[x], 5)+1, x] += 1; end; fill!(c, 0))
    for b in e; s += 2b - 1; s == 0 ? done() : (abs(s) <= 9 && (ξ[s+10] += 1); abs(s) <= 4 && (c[s+5] += 1)); end; s != 0 && done()
    π(x, k) = k == 0 ? 1 - 1 / 2x : k < 5 ? (1 - 1 / 2x)^(k - 1) / 4x^2 : (1 - 1 / 2x)^4 / 2x
    (a = [bl_igamc(5 / 2, sum((ν[k+1, x+5] - J * π(abs(x), k))^2 / (J * π(abs(x), k)) for k in 0:5) / 2) for x in (-4, -3, -2, -1, 1, 2, 3, 4)],
     b = [erfc(abs(ξ[x+10] - J) / sqrt(2J * (4abs(x) - 2))) for x in [-9:-1; 1:9]], J = J)
end

const BL_SUITE = ("frequency", "block frequency", "cumulative sums", "runs", "longest run", "matrix rank", "spectral", "non-overlapping templates", "overlapping template", "Maurer universal", "approximate entropy",
                  "random excursions", "random excursions variant", "serial", "linear complexity")
"All 15 tests: a tuple of vectors of p-values in the order of BL_SUITE, 188 in all. The excursion tests are empty if there are fewer than 500 cycles."
function bl_suite(e::AbstractVector{Bool}; fft)
    x = bl_excursions(e); s = bl_serial(e, 16)
    ([bl_frequency(e)], [bl_block(e, 128)], [bl_cusum(e), bl_cusum(reverse(e))], [bl_runs_test(e)], [bl_longest(e)], [bl_rank_test(e)], [bl_dft(e, fft)], bl_nonoverlap(e), [bl_overlap(e)], [bl_maurer(e)], [bl_apen(e, 10)],
     x.J < 500 ? Float64[] : x.a, x.J < 500 ? Float64[] : x.b, [s[1], s[2]], [bl_complexity(e)])
end
"Smallest number of `m` strings that must pass at level `a` (NIST section 4.2.1: three standard deviations below the mean)."
bl_need(m, a = 0.01) = ceil(Int, m * (1 - a - 3sqrt(a * (1 - a) / m)))
"Uniformity of p-values over ten bins (section 4.2.2); NIST asks for at least 0.0001."
function bl_uniform(p); h = zeros(10); for x in p; h[min(floor(Int, 10x), 9)+1] += 1; end; n = length(p); n == 0 ? NaN : bl_igamc(4.5, sum((h .- n / 10) .^ 2) / (n / 10) / 2); end
"First `n` binary digits of x >= 1, integer part included, as in the NIST sample files."
function bl_digits(f, n); setprecision(BigFloat, n + 64) do; x = f(); k = exponent(x); z = floor(BigInt, ldexp(x, n - 1 - k)); [c == '1' for c in string(z; base = 2)]; end; end
