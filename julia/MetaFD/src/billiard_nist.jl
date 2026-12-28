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

# ------------------------------------------------------------------ remaining five NIST SP 800-90B non-IID estimators (6.3.4, 6.3.7 - 6.3.10)
"NIST SP 800-90B section 6.3.4 compression estimate (min-entropy per bit for binary sequence `b` of 0/1 or Bool)."
function bw_compression(b; bsize::Int = 6, d::Int = 1000)
    nb = length(b) ÷ bsize; d_use = min(d, nb ÷ 4); v = nb - d_use
    v >= 10 || return NaN
    dict = zeros(Int, 1 << bsize); xs = Vector{Float64}(undef, v)
    @inbounds for i in 1:nb
        val = 0; o = (i - 1) * bsize
        for j in 1:bsize; val = (val << 1) | Int(b[o + j]); end
        prev = dict[val + 1]
        if i > d_use; xs[i - d_use] = log2(prev == 0 ? i : i - prev); end
        dict[val + 1] = i
    end
    μ = sum(xs) / v; σ = 0.5907 * sqrt(sum(x -> (x - μ)^2, xs) / (v - 1))
    x_bar = μ - 2.576 * σ / sqrt(v)
    function G(z)
        omz = 1.0 - z; s1 = 0.0; s2 = 0.0; pw = 1.0; Ntot = d_use + v
        for u in 1:Ntot
            lu = log2(u)
            if u <= d_use
                s1 += lu * pw
            elseif u < Ntot
                s1 += ((Ntot - u) / v) * lu * pw
                s2 += lu * pw
            else
                s2 += lu * pw
            end
            pw *= omz
            pw < 1e-16 && break
        end
        z * z * s1 + (z / v) * s2
    end
    K = 1 << bsize
    Estat(p) = G(p) + (K - 1) * G((1.0 - p) / (K - 1))
    p_min = 1.0 / K
    x_bar >= Estat(p_min) && return 1.0
    lo, hi = p_min, 1.0 - 1e-12
    for _ in 1:80
        mid = (lo + hi) / 2
        Estat(mid) > x_bar ? (lo = mid) : (hi = mid)
    end
    min(1.0, -log2(lo) / bsize)
end
"Shared global + local predictability min-entropy bound for NIST SP 800-90B predictor estimators (sections 6.3.7 - 6.3.10)."
function bw_pred_entropy(correct::AbstractVector{Bool}, k::Int)
    N = length(correct); N >= 2 || return NaN
    C = count(correct)
    p_glob = C == 0 ? 1.0 - 0.01^(1.0 / N) : (ph = C / N; min(1.0, ph + 2.576 * sqrt(ph * (1.0 - ph) / (N - 1))))
    rmax = 0; cur = 0
    @inbounds for c in correct; cur = c ? cur + 1 : 0; cur > rmax && (rmax = cur); end
    r = rmax + 1
    function no_run_prob(p)
        q = 1.0 - p; x = 1.0; pr = p^r
        for _ in 1:10
            x = 1.0 + q * pr * (x^(r + 1))
            (!isfinite(x) || x > 1e6) && return 0.0
        end
        den = (r + 1 - r * x) * q
        (den <= 0 || x <= 0) && return 0.0
        (1.0 - p * x) / den * exp(-(N + 1) * log(x))
    end
    lo, hi = 1e-12, 1.0 - 1e-12
    for _ in 1:64
        mid = (lo + hi) / 2
        no_run_prob(mid) > 0.99 ? (lo = mid) : (hi = mid)
    end
    p_loc = hi
    max(0.0, -log2(clamp(max(p_glob, p_loc, 1.0 / k), 1.0 / k, 1.0)))
end
"NIST SP 800-90B section 6.3.7 MultiMCW prediction estimate (symbols in 0..k-1 or Bool)."
function bw_multimcw(s; W = (63, 255, 1023, 4095))
    L = length(s); L > W[1] + 1 || return NaN
    sv = [Int(x) for x in s]; k = max(2, maximum(sv) + 1); nw = length(W)
    cnt = [zeros(Int, k) for _ in 1:nw]; last_seen = zeros(Int, k)
    sb = zeros(Int, nw); winner = 1; pred = fill(-1, nw); correct = falses(L - W[1])
    @inbounds for i in 1:L
        sym = sv[i]
        if i > W[1]
            correct[i - W[1]] = (pred[winner] == sym)
            best_sb = -1
            for j in 1:nw
                i > W[j] || continue
                pred[j] == sym && (sb[j] += 1)
                if sb[j] >= best_sb; best_sb = sb[j]; winner = j; end
            end
        end
        last_seen[sym + 1] = i
        for j in 1:nw
            cnt[j][sym + 1] += 1
            if i > W[j]; cnt[j][sv[i - W[j]] + 1] -= 1; end
            if i >= W[j]
                bc = -1; bs = 0; bl = -1
                for u in 1:k
                    c = cnt[j][u]
                    if c > bc || (c == bc && last_seen[u] > bl)
                        bc = c; bs = u - 1; bl = last_seen[u]
                    end
                end
                pred[j] = bs
            end
        end
    end
    bw_pred_entropy(correct, k)
end
"NIST SP 800-90B section 6.3.8 Lag prediction estimate (symbols in 0..k-1 or Bool)."
function bw_lag(s; D::Int = 128)
    L = length(s); L >= 3 || return NaN
    sv = [Int(x) for x in s]; k = max(2, maximum(sv) + 1)
    sb = zeros(Int, D); winner = 1; correct = falses(L - 1)
    @inbounds for i in 2:L
        sym = sv[i]
        p = i > winner ? sv[i - winner] : -1
        correct[i - 1] = (p == sym)
        best_sb = -1; nw = 1
        dmax = min(D, i - 1)
        for d in 1:dmax
            sv[i - d] == sym && (sb[d] += 1)
            if sb[d] >= best_sb; best_sb = sb[d]; nw = d; end
        end
        winner = nw
    end
    bw_pred_entropy(correct, k)
end
"NIST SP 800-90B section 6.3.9 MultiMMC prediction estimate (symbols in 0..k-1, k <= 256)."
function bw_multimmc(s; D::Int = 16, max_entries::Int = 100_000)
    L = length(s); L >= 4 || return NaN
    sv = [Int(x) for x in s]; k = max(2, maximum(sv) + 1)
    M = [Dict{UInt128, Vector{Int32}}() for _ in 1:D]
    entries = 0; sb = zeros(Int, D); winner = 1; correct = falses(L - 2); pred = fill(-1, D)
    ctxs = zeros(UInt128, D)
    @inbounds for i in 3:L
        dmax = min(D, i - 1); sym = sv[i]
        key = UInt128(0)
        for d in 1:dmax
            key = (key << 8) | UInt128(sv[i - d])
            ctxs[d] = key
            v = get(M[d], key, nothing)
            if v === nothing
                pred[d] = -1
            else
                bc = Int32(0); bs = -1
                for u in 1:k
                    if v[u] >= bc && v[u] > 0; bc = v[u]; bs = u - 1; end
                end
                pred[d] = bs
            end
        end
        correct[i - 2] = (winner <= dmax && pred[winner] == sym)
        best_sb = -1; nw = 1
        for d in 1:dmax
            pred[d] == sym && (sb[d] += 1)
            if sb[d] >= best_sb; best_sb = sb[d]; nw = d; end
            v = get(M[d], ctxs[d], nothing)
            if v !== nothing
                v[sym + 1] += Int32(1)
            elseif entries < max_entries
                nv = zeros(Int32, k); nv[sym + 1] = Int32(1)
                M[d][ctxs[d]] = nv; entries += 1
            end
        end
        winner = nw
    end
    bw_pred_entropy(correct, k)
end
"NIST SP 800-90B section 6.3.10 LZ78Y prediction estimate (symbols in 0..k-1, k <= 256)."
function bw_lz78y(s; B::Int = 16, max_dict::Int = 65536)
    L = length(s); L > B + 2 || return NaN
    sv = [Int(x) for x in s]; k = max(2, maximum(sv) + 1)
    D = [Dict{UInt128, Vector{Int32}}() for _ in 1:B]
    dict_sz = 0; correct = falses(L - B - 1); ctxs = zeros(UInt128, B)
    @inbounds for i in (B + 2):L
        sym = sv[i]; key = UInt128(0)
        for j in 1:B; key = (key << 8) | UInt128(sv[i - j]); ctxs[j] = key; end
        best_c = Int32(0); pred = -1
        for j in B:-1:1
            v = get(D[j], ctxs[j], nothing)
            v === nothing && continue
            bc = Int32(0); bs = -1
            for u in 1:k
                if v[u] >= bc && v[u] > 0; bc = v[u]; bs = u - 1; end
            end
            if bc > best_c; best_c = bc; pred = bs; end
        end
        correct[i - B - 1] = (pred == sym)
        added = false
        for j in B:-1:1
            v = get(D[j], ctxs[j], nothing)
            if v !== nothing
                v[sym + 1] += Int32(1)
            elseif !added && dict_sz < max_dict
                nv = zeros(Int32, k); nv[sym + 1] = Int32(1)
                D[j][ctxs[j]] = nv; dict_sz += 1; added = true
            end
        end
    end
    bw_pred_entropy(correct, k)
end
"""
Complete NIST SP 800-90B non-IID min-entropy assessment: all 10 binary estimators on `bits` (0/1 or Bool)
and all 7 multi-symbol estimators on `syms` (optional; if omitted, only binary is evaluated).
"""
function bw_sp90b_all(bits; syms = nothing)
    bv = Int.(bits)
    b_res = (mcv = bw_mcv(bv), collision = bw_collision(bv), markov = bw_markov(bv), compression = bw_compression(bv),
             ttuple = bw_ttuple(bv), lrs = bw_lrs(bv), multimcw = bw_multimcw(bv), lag = bw_lag(bv),
             multimmc = bw_multimmc(bv), lz78y = bw_lz78y(bv))
    b_vals = filter(isfinite, collect(values(b_res)))
    h_bit = isempty(b_vals) ? NaN : minimum(b_vals)
    if syms === nothing
        return (bit = b_res, H_bit = h_bit)
    end
    sv = Int.(syms)
    s_res = (mcv = bw_mcv(sv), ttuple = bw_ttuple(sv), lrs = bw_lrs(sv),
             multimcw = bw_multimcw(sv), lag = bw_lag(sv), multimmc = bw_multimmc(sv), lz78y = bw_lz78y(sv))
    s_vals = filter(isfinite, collect(values(s_res)))
    (bit = b_res, H_bit = h_bit, sym = s_res, H_sym = isempty(s_vals) ? NaN : minimum(s_vals))
end

# ------------------------------------------------------------------ extended Diehard / TestU01-class statistical PRNG tests
"Marsaglia birthday spacings test on `b`-bit words in blocks of `m` (exact two-sided Poisson p-value)."
function bl_birthday_spacings(e::AbstractVector{Bool}; m::Int = 512, b::Int = 24)
    nw = length(e) ÷ b; K = nw ÷ m; K >= 1 || return NaN
    W = Vector{UInt32}(undef, m); S = Vector{UInt32}(undef, m - 1); Y = 0
    @inbounds for t in 0:K-1
        base = t * m * b
        for j in 1:m
            z = UInt32(0); o = base + (j - 1) * b
            for u in 1:b; z = (z << 1) | UInt32(e[o + u]); end
            W[j] = z
        end
        sort!(W)
        for j in 1:m-1; S[j] = W[j + 1] - W[j]; end
        sort!(S)
        for j in 1:m-2; S[j] == S[j + 1] && (Y += 1); end
    end
    λ = K * (Float64(m)^3 / (4.0 * exp2(b)))
    p_le = gamma_inc(Y + 1.0, λ)[2]
    p_ge = Y == 0 ? 1.0 : gamma_inc(Float64(Y), λ)[1]
    min(1.0, 2.0 * min(p_le, p_ge))
end
"Missing `w`-bit word occupancy test (exact mean & variance of empty bins across non-overlapping `w`-bit words)."
function bl_gorilla(e::AbstractVector{Bool}; w::Int = 0)
    w_use = w > 0 ? w : clamp(floor(Int, log2(max(16, length(e) / 24))), 8, 15)
    M = length(e) ÷ w_use; K = 1 << w_use; M >= K ÷ 2 || return NaN
    seen = falses(K)
    @inbounds for i in 0:M-1
        z = 0; o = i * w_use
        for j in 1:w_use; z = (z << 1) | Int(e[o + j]); end
        seen[z + 1] = true
    end
    Z = K - count(seen)
    p1 = exp(M * log1p(-1.0 / K)); p2 = exp(M * log1p(-2.0 / K))
    μ = K * p1; v = max(1e-12, μ + K * (K - 1) * p2 - μ * μ)
    erfc(abs(Z - μ) / sqrt(2.0 * v))
end
"64 x 64 binary matrix rank test (TestU01 BigCrush class)."
function bl_rank64_test(e::AbstractVector{Bool})
    M = 64; N = length(e) ÷ (M * M); N >= 10 || return NaN
    f = zeros(3); R = zeros(UInt64, M)
    @inbounds for k in 0:N-1
        base = k * M * M
        for i in 1:M
            z = UInt64(0); o = base + (i - 1) * M
            for j in 1:M; z = (z << 1) | UInt64(e[o + j]); end
            R[i] = z
        end
        rk = 0
        for col in (M - 1):-1:0
            p = findnext(x -> ((x >> col) & 0x1) == 0x1, R, rk + 1)
            p === nothing && continue
            rk += 1; R[rk], R[p] = R[p], R[rk]
            for i in (rk + 1):M; ((R[i] >> col) & 0x1) == 0x1 && (R[i] ⊻= R[rk]); end
        end
        f[rk == M ? 1 : rk == M - 1 ? 2 : 3] += 1
    end
    q = bl_rank_law(M); exp(-sum((f .- N .* q) .^ 2 ./ (N .* q)) / 2)
end
"Knuth / TestU01 gap test on 32-bit uniforms falling in [alpha, beta)."
function bl_gap_test(e::AbstractVector{Bool}; alpha = 0.0, beta = 0.5, tmax::Int = 10)
    nw = length(e) ÷ 32; nw >= 200 || return NaN
    p = beta - alpha; cnt = zeros(Int, tmax + 1); gap = 0; started = false; tot = 0
    @inbounds for i in 0:nw-1
        z = UInt32(0); o = i * 32
        for j in 1:32; z = (z << 1) | UInt32(e[o + j]); end
        u = z * 2.3283064365386963e-10
        if alpha <= u < beta
            if started; cnt[min(gap, tmax) + 1] += 1; tot += 1; end
            started = true; gap = 0
        elseif started
            gap += 1
        end
    end
    tot >= 50 || return NaN
    q = [r < tmax ? p * (1.0 - p)^r : (1.0 - p)^tmax for r in 0:tmax]
    bl_igamc(tmax / 2, sum((cnt .- tot .* q) .^ 2 ./ (tot .* q)) / 2)
end
"Knuth / TestU01 permutation test on consecutive 4-tuples of 32-bit words (24 permutations, 23 DOF)."
function bl_permutation_test(e::AbstractVector{Bool})
    nw = length(e) ÷ 32; N = nw ÷ 4; N >= 120 || return NaN
    cnt = zeros(Int, 24); w = Vector{UInt32}(undef, 4); used = 0
    @inbounds for k in 0:N-1
        base = k * 128
        for j in 1:4
            z = UInt32(0); o = base + (j - 1) * 32
            for u in 1:32; z = (z << 1) | UInt32(e[o + u]); end
            w[j] = z
        end
        (w[1] == w[2] || w[1] == w[3] || w[1] == w[4] || w[2] == w[3] || w[2] == w[4] || w[3] == w[4]) && continue
        c1 = (w[1] > w[2]) + (w[1] > w[3]) + (w[1] > w[4])
        c2 = (w[2] > w[3]) + (w[2] > w[4])
        c3 = (w[3] > w[4])
        cnt[c1 * 6 + c2 * 2 + c3 + 1] += 1; used += 1
    end
    expc = used / 24.0
    bl_igamc(23.0 / 2, sum((c - expc)^2 / expc for c in cnt) / 2)
end
"Knuth / TestU01 coupon collector test on 3-bit symbols (d = 8 categories, exact Stirling distribution)."
function bl_coupon_test(e::AbstractVector{Bool}; rmax::Int = 32)
    d = 8; ns = length(e) ÷ 3; ns >= 500 || return NaN
    cnt = zeros(Int, rmax - d + 1); seen = UInt8(0); r = 0; tot = 0
    @inbounds for i in 0:ns-1
        o = i * 3; sym = (Int(e[o + 1]) << 2) | (Int(e[o + 2]) << 1) | Int(e[o + 3])
        seen |= UInt8(1) << sym; r += 1
        if seen == 0xff
            cnt[min(r, rmax) - d + 1] += 1; tot += 1; seen = UInt8(0); r = 0
        end
    end
    tot >= 100 || return NaN
    # Exact Stirling numbers of the second kind S(n, k) for k = d - 1
    S = zeros(Float64, rmax, d); S[1, 1] = 1.0
    for n in 2:rmax-1, k in 1:min(n, d-1); S[n, k] = k * S[n - 1, k] + (k > 1 ? S[n - 1, k - 1] : 0.0); end
    fd = factorial(d)
    pr = [fd * S[len - 1, d - 1] / Float64(d)^len for len in d:rmax-1]
    push!(pr, max(1e-12, 1.0 - sum(pr)))
    # Merge adjacent low-expectation bins so every expected count >= 5
    ob = Float64[]; ex = Float64[]; co = 0.0; ce = 0.0
    for i in eachindex(pr)
        co += cnt[i]; ce += tot * pr[i]
        if ce >= 5.0 || i == length(pr)
            if ce < 5.0 && !isempty(ex); ob[end] += co; ex[end] += ce; else; push!(ob, co); push!(ex, ce); end
            co = 0.0; ce = 0.0
        end
    end
    length(ex) >= 2 || return NaN
    bl_igamc((length(ex) - 1) / 2, sum((o - x)^2 / x for (o, x) in zip(ob, ex)) / 2)
end
"Multi-lag bit autocorrelation chi-square test across `lags`."
function bl_autocorr_test(e::AbstractVector{Bool}; lags = (1, 2, 3, 4, 8, 16, 32, 64))
    n = length(e); n > maximum(lags) + 100 || return NaN
    chi2 = 0.0
    for lag in lags
        s = 0; m = n - lag
        @inbounds for i in 1:m; s += (e[i] == e[i + lag]) ? 1 : -1; end
        chi2 += (s * s) / m
    end
    bl_igamc(length(lags) / 2, chi2 / 2)
end
"Extended Diehard/TestU01-class statistical PRNG battery (7 tests beyond NIST SP 800-22)."
function bl_extended_suite(e::AbstractVector{Bool})
    (birthday = bl_birthday_spacings(e), gorilla = bl_gorilla(e), rank64 = bl_rank64_test(e),
     gap = bl_gap_test(e), permutation = bl_permutation_test(e), coupon = bl_coupon_test(e),
     autocorr = bl_autocorr_test(e))
end
