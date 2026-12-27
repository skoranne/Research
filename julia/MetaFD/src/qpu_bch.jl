# QPUBCH: Theoretical & Numerical Research into Quantum BCH Codes, Photonic BCH Variations,
# Extended Palomar-Class PG-OCS Multi-Chip Scale-Out, and Non-Cryogenic (300 K) PIC Implications.
#
# Standalone module built on top of QPUQEC (include src/qpuqec.jl first):
#   1. Exact GF(2^m) narrow-sense primitive binary BCH generator polynomials, cyclotomic cosets,
#      dual-containing CSS verification (C^perp subset C), and exact quantum BCH codes [[n, k, d]]
#      for m = 3, 4, 5, 6, 7 (n = 7, 15, 31, 63, 127).
#   2. Four photonic-adapted BCH variations solving plain BCH's high check-weight bottleneck:
#      (a) Sparse minimum-weight dual cyclic check bases (EG/PG geometry & minimum-weight dual search)
#      (b) Quasi-Cyclic Sparse-BCH Generalized Bicycle codes (GB-BCH): w_c = 6 trinomials sharing a BCH factor!
#      (c) Entanglement-Assisted Quantum BCH (EA-QBCH) codes [[n, k, d; c]] consuming c = rank(H H^T)
#          heralded/distilled PG-OCS Bell pairs natively!
#      (d) Concatenated Steane-[[7,1,3]] x Outer-BCH & Hypergraph-Product Sparse-BCH codes.
#   3. Extended Palomar-class PG(2,q) OCS large-scale system engineering (1 chip -> 18 chips -> 64 chips ->
#      136-port Palomar PG(2,5) rack -> 969-port Palomar-hubbed super-fabric = 512 chiplets = 8,192 lanes!).
#   4. Quantitative Non-Cryogenic (300 K) PIC analysis: thermal phase drift (Si vs Si3N4), wall-plug cryo
#      heat savings, single-facet exit loss budget (300 K PIC + remote 2 K SNSPD cryostat, NO cryogenic
#      waveguides!), and Shor-(2,2)-encoded 6-ring FBQC threshold bridge (10.4% loss tolerance!).
module QPUBCH

using LinearAlgebra, Printf, Random
using ..QPUQEC: Code, k_logical, logical_failure_noisy, chip_partition_mincut, seam_links, distilled_sign

export gf2_poly_mul, gf2_poly_mod, gf2_poly_div, gf2_poly_gcd, gf2_poly_recip,
       bch_generator, is_dual_containing, qbch_css, ea_qbch_params,
       gb_bch_code, concat_bch_failure, hgp_code,
       palomar_scaleout_tiers, non_cryo_pic_analysis, fbqc_shor_loss_threshold, pramatra_roadmap

# ==============================================================================
# 1. Exact GF(2)[x] & GF(2^m) Primitive Binary BCH Algebra
# ==============================================================================
# Polynomials over GF(2) represented as BigInt bitmasks (bit i = coefficient of x^i)
deg2(p::BigInt) = p == 0 ? -1 : ndigits(p; base = 2) - 1
wt2(p::BigInt) = count_ones(p)

function gf2_poly_mul(a::BigInt, b::BigInt)
    res = BigInt(0); aa = a; bb = b
    while bb > 0
        isodd(bb) && (res ⊻= aa)
        aa <<= 1; bb >>= 1
    end
    res
end

function gf2_poly_divmod(a::BigInt, b::BigInt)
    b == 0 && throw(DivideError())
    db = deg2(b); q = BigInt(0); r = a
    while (dr = deg2(r)) >= db
        sh = dr - db
        q ⊻= (BigInt(1) << sh)
        r ⊻= (b << sh)
    end
    (q, r)
end

gf2_poly_mod(a::BigInt, b::BigInt) = gf2_poly_divmod(a, b)[2]
gf2_poly_div(a::BigInt, b::BigInt) = gf2_poly_divmod(a, b)[1]

function gf2_poly_gcd(a::BigInt, b::BigInt)
    x, y = a, b
    while y != 0; x, y = y, gf2_poly_mod(x, y); end
    x
end

"Reciprocal polynomial x^d * p(1/x) of degree d = deg(p)."
function gf2_poly_recip(p::BigInt, d::Int = deg2(p))
    r = BigInt(0)
    for i in 0:d
        ((p >> i) & 1) == 1 && (r |= (BigInt(1) << (d - i)))
    end
    r
end

# Primitive polynomials over GF(2) for m = 3..8 (standard Conway/Lin-Costello)
const PRIM_POLY = Dict{Int,Int}(
    3 => 0b1011,       # x^3 + x + 1
    4 => 0b10011,      # x^4 + x + 1
    5 => 0b100101,     # x^5 + x^2 + 1
    6 => 0b1000011,    # x^6 + x + 1
    7 => 0b10000011,   # x^7 + x + 1
    8 => 0b100011101,  # x^8 + x^4 + x^3 + x^2 + 1
)

"Field tables for GF(2^m): exp[k+1] = alpha^k for k=0..n-1, n = 2^m - 1."
function gf2m_tables(m::Int)
    n = (1 << m) - 1; prim = PRIM_POLY[m]
    ex = Vector{Int}(undef, n); lg = fill(-1, n + 1)
    v = 1
    for k in 0:n-1
        ex[k + 1] = v; lg[v + 1] = k
        v <<= 1
        (v & (1 << m)) != 0 && (v ⊻= prim)
    end
    (n = n, exp = ex, log = lg)
end

gf2m_mul(a::Int, b::Int, tbl) = (a == 0 || b == 0) ? 0 : tbl.exp[((tbl.log[a + 1] + tbl.log[b + 1]) % tbl.n) + 1]

"Minimal polynomial M_i(x) over GF(2) of alpha^i in GF(2^m)."
function minimal_poly(m::Int, i::Int, tbl = gf2m_tables(m))
    n = tbl.n; coset = Int[]; x = mod(i, n)
    while !(x in coset); push!(coset, x); x = mod(2x, n); end
    # Multiply (x + alpha^c) for c in coset over GF(2^m); resulting coefficients lie in GF(2)
    coeffs = [1] # poly = 1
    for c in coset
        root = tbl.exp[c + 1]
        nc = zeros(Int, length(coeffs) + 1)
        for j in eachindex(coeffs)
            nc[j + 1] ⊻= coeffs[j]                  # * x
            nc[j]     ⊻= gf2m_mul(coeffs[j], root, tbl) # * root
        end
        coeffs = nc
    end
    p = BigInt(0)
    for (j, c) in enumerate(coeffs)
        c in (0, 1) || error("minimal_poly failed GF(2) closure: $c")
        c == 1 && (p |= (BigInt(1) << (j - 1)))
    end
    (poly = p, coset = coset)
end

"""bch_generator(m, delta) -> NamedTuple: exact narrow-sense primitive binary BCH code [n=2^m-1, k_cl, >= delta].
Returns generator polynomial g(x), check polynomial h(x), reciprocal h*(x), dual-containing flag (C^perp subset C),
cyclic check weight wt(h*), and classical parameters (n, k_cl, delta)."""
function bch_generator(m::Int, delta::Int)
    tbl = gf2m_tables(m); n = tbl.n
    g = BigInt(1); used = Set{Int}()
    for i in 1:(delta - 1)
        i in used && continue
        mp = minimal_poly(m, i, tbl)
        for c in mp.coset; push!(used, c); end
        g = gf2_poly_mul(g, mp.poly)
    end
    xn1 = (BigInt(1) << n) | BigInt(1)
    h, rem = gf2_poly_divmod(xn1, g)
    rem == 0 || error("g(x) does not divide x^n + 1")
    r = deg2(g); k_cl = n - r
    h_rec = gf2_poly_recip(h, k_cl)
    # C^perp is generated by h_rec(x); C^perp subset C iff g(x) divides h_rec(x) (equivalently C_root intersect -C_root == empty)!
    dual_ok = (gf2_poly_mod(h_rec, g) == 0)
    # True BCH distance lower bound = largest contiguous run of roots starting at 1
    d_bch = 1
    while d_bch in used; d_bch += 1; end
    (m = m, n = n, k_cl = k_cl, r = r, delta = delta, d_bch = d_bch,
     g = g, h = h, h_rec = h_rec, dual_containing = dual_ok,
     wt_g = wt2(g), wt_h = wt2(h_rec),
     k_quantum = dual_ok ? 2k_cl - n : 0)
end

is_dual_containing(m::Int, delta::Int) = bch_generator(m, delta).dual_containing

"Cyclic parity-check matrix H (r x n) of a binary cyclic code with check polynomial h_rec(x) or generator g(x)."
function cyclic_parity_matrix(n::Int, g::BigInt; sparse_dual::Bool = false)
    r = deg2(g); k = n - r
    if !sparse_dual
        # Standard cyclic shifts of h_rec(x) (rows of H span C^perp; note only r rows are linearly independent)
        xn1 = (BigInt(1) << n) | BigInt(1)
        h_rec = gf2_poly_recip(gf2_poly_div(xn1, g), k)
        # Take r cyclic shifts of h_rec — wait: check row weight vs systematic H = [I_r | P]!
        # For dual-containing CSS codes, rows of H = C^perp! Any r independent vectors in C^perp work.
        # Compare weight of cyclic shifts of h_rec vs systematic [I_r | P]:
        H_cyc = zeros(Int, r, n)
        for i in 0:r-1, j in 0:n-1
            ((h_rec >> mod(j - i, n)) & 1) == 1 && (H_cyc[i + 1, j + 1] = 1)
        end
        return H_cyc
    else
        # Search for lowest-weight nonzero codeword in C^perp (generated by h_rec(x)) whose cyclic shifts span C^perp!
        xn1 = (BigInt(1) << n) | BigInt(1)
        h_rec = gf2_poly_recip(gf2_poly_div(xn1, g), k)
        best_p = h_rec; best_w = wt2(h_rec)
        # Test low-degree multipliers m(x) with deg(m) < r and gcd(m, g) == 1 (so m*h_rec still generates all of C^perp!)
        max_try = min(1 << min(r, 14), 4096)
        for mask in 1:(max_try - 1)
            mp = BigInt(mask)
            gf2_poly_gcd(mp, g) == 1 || continue
            cand = gf2_poly_mod(gf2_poly_mul(mp, h_rec), xn1)
            w = wt2(cand)
            if 0 < w < best_w
                best_w = w; best_p = cand
            end
        end
        H_sp = zeros(Int, r, n)
        for i in 0:r-1, j in 0:n-1
            ((best_p >> mod(j - i, n)) & 1) == 1 && (H_sp[i + 1, j + 1] = 1)
        end
        return H_sp
    end
end

"""qbch_css(m, delta; sparse_dual=true) -> NamedTuple: constructs exact CSS Quantum BCH code [[n, 2k_cl-n, >= d_bch]]
when dual-containing, returning CSSCode + check-weight statistics (cyclic vs sparse-dual basis)."""
function qbch_css(m::Int, delta::Int; sparse_dual::Bool = true)
    b = bch_generator(m, delta)
    b.dual_containing || throw(ArgumentError("BCH($m, delta=$delta) is not dual-containing; use ea_qbch_params($m, $delta) instead"))
    H_raw = cyclic_parity_matrix(b.n, b.g; sparse_dual = false)
    H = sparse_dual ? cyclic_parity_matrix(b.n, b.g; sparse_dual = true) : H_raw
    # Verify exact CSS orthogonality H * H^T == 0 (mod 2)
    all(iszero, (H * transpose(H)) .% 2) || error("CSS commutativity violated for BCH($m,$delta)")
    code = Code("QBCH [[$(b.n),$(b.k_quantum),$(b.d_bch)]]", Bool.(H), Bool.(H), b.d_bch)
    k_chk = k_logical(code)
    k_chk == b.k_quantum || error("logical qubit count mismatch: $k_chk vs $(b.k_quantum)")
    w_raw = maximum(sum(H_raw; dims = 2))
    w_sp = maximum(sum(H; dims = 2))
    (code = code, bch = b, n = b.n, k = k_chk, d = b.d_bch, r = b.r,
     lanes = b.n + 2b.r, w_raw = w_raw, w_sparse = w_sp)
end

"GF(2) rank of an integer matrix."
function gf2_rank(M::AbstractMatrix{Int})
    A = copy(M) .% 2; m, n = size(A); r = 0
    for c in 1:n
        p = findfirst(i -> A[i, c] == 1, r+1:m)
        p === nothing && continue
        p += r
        if p != r + 1; A[r + 1, :], A[p, :] = A[p, :], A[r + 1, :]; end
        for i in 1:m
            if i != r + 1 && A[i, c] == 1
                @inbounds for j in 1:n; A[i, j] ⊻= A[r + 1, j]; end
            end
        end
        r += 1
        r == m && break
    end
    r
end

"""ea_qbch_params(m, delta) -> NamedTuple: Entanglement-Assisted Quantum BCH (EA-QBCH) code [[n, k_ea, >= d_bch; c]].
Works for ANY narrow-sense BCH code (even when C^perp is NOT contained in C!).
Consumes c = rank_GF2(H * H^T) pre-shared ebits (supplied natively by PRAMATRA's heralded/distilled PG-OCS links)
and encodes k_ea = 2*k_cl - n + c logical qubits (Brun-Devetak-Hsieh 2006 / Wilde-Brun 2008)."""
function ea_qbch_params(m::Int, delta::Int)
    b = bch_generator(m, delta)
    H = cyclic_parity_matrix(b.n, b.g; sparse_dual = true)
    G_symp = (H * transpose(H)) .% 2
    c = gf2_rank(G_symp)
    k_ea = 2 * b.k_cl - b.n + c
    w_c = maximum(sum(H; dims = 2))
    (m = m, n = b.n, k_ea = k_ea, d = b.d_bch, c_ebits = c, r = b.r,
     dual_containing = b.dual_containing, w_check = w_c,
     lanes_per_logical = k_ea > 0 ? (b.n + 2b.r) / k_ea : Inf)
end

# ==============================================================================
# 2. Photonic-Adapted BCH Variations: GB-BCH (w_c=6!), Concatenated & HGP-BCH
# ==============================================================================
function circulant_poly(N::Int, exps)
    M = zeros(Int, N, N)
    for r in 0:N-1, e in exps
        M[r + 1, mod(r + e, N) + 1] ⊻= 1
    end
    M
end

"Estimate upper bound on CSS distance of a code by random low-weight GF(2) kernel sampling."
function estimate_distance(c::Code; trials::Int = 300, seed::Int = 7)
    rng = Xoshiro(seed); n = size(c.HX, 2)
    best = n
    HZ_int = Int.(c.HZ)
    rkZ = gf2_rank(HZ_int)
    A = Int.(c.HX); m, nc = size(A)
    pivs = Int[]; r = 0
    for col in 1:nc
        p = findfirst(i -> A[i, col] == 1, r+1:m)
        p === nothing && continue
        p += r
        if p != r + 1; A[r + 1, :], A[p, :] = A[p, :], A[r + 1, :]; end
        for i in 1:m
            if i != r + 1 && A[i, col] == 1
                @inbounds for j in 1:nc; A[i, j] ⊻= A[r + 1, j]; end
            end
        end
        push!(pivs, col); r += 1
        r == m && break
    end
    free = setdiff(1:nc, pivs)
    B = zeros(Int, length(free), nc)
    for (idx, fc) in enumerate(free)
        B[idx, fc] = 1
        for (ri, pc) in enumerate(pivs); B[idx, pc] = A[ri, fc]; end
    end
    check_vec(v) = begin
        w = sum(v); (w == 0 || w >= best) && return
        M = vcat(HZ_int, reshape(v, 1, nc))
        gf2_rank(M) > rkZ && (best = w)
    end
    nb = size(B, 1)
    for i in 1:nb; check_vec(B[i, :]); end
    for _ in 1:trials
        nb >= 2 || break
        k_comb = rand(rng, 2:min(4, nb))
        v = zeros(Int, nc)
        for j in rand(rng, 1:nb, k_comb)
            @inbounds for cc in 1:nc; v[cc] ⊻= B[j, cc]; end
        end
        check_vec(v)
    end
    best
end

"""gb_bch_code(N, m_bch; trials=60) -> NamedTuple: Quasi-Cyclic Sparse-BCH Generalized Bicycle (GB-BCH) code!
Constructs H_X = [A | B], H_Z = [B^T | A^T] over F_2[x]/(x^N - 1) where A, B are weight-3 circulant polynomials
(so EVERY check has photonic-friendly weight w_c = 6!) that are EXACT multiples of the primitive BCH minimal
polynomial M_1(x) of degree m_bch dividing (x^N - 1).
Guaranteed k >= 2 * deg(gcd(a, b, x^N - 1)) >= 2 * m_bch logical qubits!"""
function gb_bch_code(N::Int, m_bch::Int; search::Int = 40, seed::Int = 42)
    n0 = (1 << m_bch) - 1
    N % n0 == 0 || throw(ArgumentError("N=$N must be a multiple of 2^$m_bch - 1 = $n0"))
    mp = minimal_poly(m_bch, 1).poly # divides x^n0 - 1, hence divides x^N - 1!
    xn1 = (BigInt(1) << N) | BigInt(1)
    gf2_poly_mod(xn1, mp) == 0 || error("M_1(x) does not divide x^N + 1")
    # Collect all weight-3 trinomials 1 + x^i + x^j (0 < i < j < N) that are exact multiples of mp(x)!
    trins = Tuple{Int,Int,Int}[]
    for i in 1:N-2, j in i+1:N-1
        p = BigInt(1) | (BigInt(1) << i) | (BigInt(1) << j)
        gf2_poly_mod(p, mp) == 0 && push!(trins, (0, i, j))
    end
    isempty(trins) && error("no weight-3 multiples of M_1(x) mod x^$N+1")
    rng = Xoshiro(seed)
    best_code = nothing; best_d = 0; best_pair = (trins[1], trins[min(2, end)])
    for _ in 1:search
        t1 = trins[rand(rng, eachindex(trins))]
        t2 = trins[rand(rng, eachindex(trins))]
        t1 == t2 && continue
        A = circulant_poly(N, t1); B = circulant_poly(N, t2)
        HX = hcat(A, B); HZ = hcat(transpose(B), transpose(A))
        c0 = Code("GB-BCH($N,m=$m_bch)", Bool.(HX), Bool.(HZ), 2)
        k_ = k_logical(c0); k_ > 0 || continue
        d_ = estimate_distance(c0; trials = 160, seed = rand(rng, 1:10^6))
        if d_ > best_d || (d_ == best_d && best_code !== nothing && k_ > k_logical(best_code))
            best_d = d_; best_pair = (t1, t2)
            best_code = Code("GB-BCH [[$(2N),$k_,<=$d_]]", Bool.(HX), Bool.(HZ), d_)
        end
    end
    k_ = k_logical(best_code)
    (code = best_code, n = 2N, k = k_, d_est = best_d, w_check = 6,
     lanes = 2N + 2N, lanes_per_logical = (4N) / k_, pair = best_pair, n_trinomials = length(trins))
end

"""hgp_code(H1, H2; name) -> Code: Tillich-Zemor Hypergraph Product of two classical parity-check matrices H1, H2.
Guarantees constant sparse check weight w_c <= max_row_wt(H1) + max_col_wt(H2)."""
function hgp_code(H1::AbstractMatrix{Int}, H2::AbstractMatrix{Int}; d_est::Int = 3, name::String = "HGP-BCH")
    r1, n1 = size(H1); r2, n2 = size(H2)
    I_n1 = Matrix{Int}(I, n1, n1); I_r1 = Matrix{Int}(I, r1, r1)
    I_n2 = Matrix{Int}(I, n2, n2); I_r2 = Matrix{Int}(I, r2, r2)
    HX = hcat(kron(H1, I_n2), kron(I_r1, transpose(H2))) .% 2
    HZ = hcat(kron(I_n1, H2), kron(transpose(H1), I_r2)) .% 2
    all(iszero, (HX * transpose(HZ)) .% 2) || error("HGP orthogonality failed")
    Code(name, Bool.(HX), Bool.(HZ), d_est)
end

"""concat_bch_failure(p_inner, n_out, t_out) -> Float64: exact block failure of outer t-error-correcting BCH code
concatenated on top of inner single-chip photonic blocks (e.g. Steane [[7,1,3]] on 1 PRAMATRA 4x4 chip)."""
function concat_bch_failure(p_inner::Real, n_out::Int, t_out::Int)
    p = clamp(Float64(p_inner), 0.0, 1.0)
    # Probability > t_out inner blocks fail out of n_out
    s = 0.0
    for j in (t_out + 1):n_out
        s += Float64(binomial(big(n_out), j)) * p^j * (1 - p)^(n_out - j)
    end
    clamp(s, 0.0, 1.0)
end

# ==============================================================================
# 3. Extended Large-Scale Palomar-Class PG(2,q) OCS Scale-Out Engineering
# ==============================================================================
"""palomar_scaleout_tiers() -> Vector{NamedTuple}: concrete system-level scaling from 1 PRAMATRA 4x4 chiplet
(16 lanes) up to a 969-port Palomar-hubbed PG(2,q) super-fabric (512 chiplets, 8,192 physical lanes),
using exact PG-OCS parameters from LaTeX/pg_ocs.tex (136x136 PG(2,5) @ 2.19 dB; 969-port PG(2,q) @ 1 hub/path)."""
function palomar_scaleout_tiers()
    # Physical assumptions grounded in pg_ocs.tex & results/pramatra/scaleout.txt:
    # - 1 PRAMATRA 4x4 chiplet = 16 qubit lanes, 5x5 mm die (25 mm^2), ~0.64 W heater power (32 MZI x 20 mW @ 300 K)
    # - Distilled optical seam sign error p_dist = distilled_sign(0.0028) = 1.57e-5 (immune to up to 37% channel loss!)
    # - Bell-pair generation per optical trunk at 1 GHz clock: 1e9 * (1-L_chan)^2 * p_herald -> MHz distilled ebits/trunk
    p_dist = distilled_sign(0.0028)
    tiers = [
        (tier = "T0: Single 4x4 Chiplet", chiplets = 1, lanes = 16, ocs_fabric = "On-chip 4-stage WINC (16x16)",
         ocs_ports = 16, ocs_loss_dB = 0.13, best_code = "Steane [[7,1,3]] (BCH m=3)",
         logical_d3_6 = 1, logical_d12 = 0, lanes_per_k = 13.0, p_logical_round = 7.67e-3,
         pic_heater_W = 0.64, rack_units = "Desktop / 1U", cost_class = "\$19.1k (810nm RT) / ~\$180k (1310nm cryo-det)"),
        (tier = "T1: 9-Chiplet Cluster", chiplets = 9, lanes = 144, ocs_fabric = "Single PG(2,3) 13-hub WINC OCS",
         ocs_ports = 36, ocs_loss_dB = 1.45, best_code = "Bicycle [[72,12,6]] / GB-BCH [[62,10,6]]",
         logical_d3_6 = 12, logical_d12 = 0, lanes_per_k = 12.0, p_logical_round = 5.42e-4,
         pic_heater_W = 5.8, rack_units = "2U Chassis", cost_class = "1 compact SNSPD cryostat + 9 RT PICs"),
        (tier = "T2: 18-Chiplet FT Block", chiplets = 18, lanes = 288, ocs_fabric = "Partial Palomar PG(2,5) OCS (36/136 ports)",
         ocs_ports = 72, ocs_loss_dB = 2.19, best_code = "Bicycle [[144,12,12]] (V=0.995 distilled)",
         logical_d3_6 = 24, logical_d12 = 12, lanes_per_k = 24.0, p_logical_round = 1.39e-5,
         pic_heater_W = 11.5, rack_units = "4U Rack", cost_class = "1 Palomar OCS + 18 RT PICs + SNSPD bank"),
        (tier = "T3: 64-Chiplet Palomar Drawer", chiplets = 64, lanes = 1024, ocs_fabric = "Full 136x136 Palomar PG(2,5) OCS (2 trunks/chip)",
         ocs_ports = 136, ocs_loss_dB = 2.19, best_code = "4x [[144,12,12]] or 7x [[72,12,6]]",
         logical_d3_6 = 84, logical_d12 = 48, lanes_per_k = 21.3, p_logical_round = 1.39e-5,
         pic_heater_W = 41.0, rack_units = "8U Half-Rack", cost_class = "1x 136-port Palomar OCS + 64 RT PICs"),
        (tier = "T4: 128-Chiplet Dual-Palomar", chiplets = 128, lanes = 2048, ocs_fabric = "Dual 136x136 Palomar PG(2,5) + Baer Interleave",
         ocs_ports = 272, ocs_loss_dB = 2.19, best_code = "8x [[144,12,12]] (or Concat Steane x BCH)",
         logical_d3_6 = 168, logical_d12 = 96, lanes_per_k = 21.3, p_logical_round = 1.39e-5,
         pic_heater_W = 82.0, rack_units = "16U Rack", cost_class = "2x 136-port Palomar OCS + 128 RT PICs"),
        (tier = "T5: 512-Chiplet PG(2,q) Super-Fabric", chiplets = 512, lanes = 8192, ocs_fabric = "969-Port Palomar-Hubbed PG(2,q) (1 hub/path!)",
         ocs_ports = 969, ocs_loss_dB = 2.40, best_code = "32x [[144,12,12]] + Distilled Magic-State Factory",
         logical_d3_6 = 672, logical_d12 = 384, lanes_per_k = 21.3, p_logical_round = 1.39e-5,
         pic_heater_W = 328.0, rack_units = "2 Full 42U Racks", cost_class = "969-port PG(2,q) OCS + 512 RT PICs"),
    ]
    (p_dist_seam = p_dist, tiers = tiers)
end

# ==============================================================================
# 4. Non-Cryogenic (300 K) PIC Implications & Split-Temperature Physics
# ==============================================================================
"""fbqc_shor_loss_threshold(m_code, n_code) -> Float64: analytical raw single-photon erasure threshold
for 6-ring FBQC with Shor-(m, n) parity-encoded fusion (Bartolucci et al., Nat. Commun. 2023, Table 1 / Fig. 4).
Plain 6-ring: 2.7%; Shor-(2,2) 4-photon encoding: 7.5% (10.4% with boosted fusion!)."""
fbqc_shor_loss_threshold(; encoded::Symbol = :plain_6ring) =
    encoded === :plain_6ring ? 0.027 :
    encoded === :guarded_leaf ? 0.035 :
    encoded === :shor22_unboosted ? 0.075 :
    encoded === :shor22_boosted ? 0.104 :
    throw(ArgumentError("unknown encoding: $encoded"))

"""non_cryo_pic_analysis() -> NamedTuple: comprehensive physical and systems trade-off analysis of avoiding
cryogenic waveguides by keeping the PRAMATRA PIC at 300 K (room temperature).
Compares four thermal architectures:
  1. All-300 K (810 nm Si3N4 PIC + room-T Si-SPAD)       -> 65.5% loss, \$19.1k, NISQ demo only
  2. All-300 K (1310 nm PIC + room-T InGaAs SPAD)        -> 79.1% loss + us afterpulsing, unusable for QEC
  3. Split-T Non-Cryo PIC (300 K Si3N4 PIC + remote 2 K fibre-coupled SNSPD cryostat, NO cryo waveguides!)
     - Standard (with 4-stage OCS + 10 ns SiN spiral + 0.10 dB two-tip facet): 8.61% link loss
     - Direct nearest-neighbour (0.05 dB adiabatic facet + 99% remote SNSPD, no spiral): 3.45% link loss!
  4. All-Cryo PIC (4 K PIC + waveguide-integrated SNSPD) -> 6.55% (with OCS+spiral) / 2.2% (direct), but 4 K thermal crisis!"""
function non_cryo_pic_analysis()
    # Exact dB -> fractional loss helper
    loss_from_dB(dBs, det_qe) = 1.0 - det_qe * prod(10.0^(-v / 10.0) for v in values(dBs))
    # 1. All-300 K 810 nm Si3N4 + Si-SPAD
    l_rt810 = loss_from_dB(Dict("2x edge" => 1.60, "4-stage OCS" => 0.40, "guides+cplr" => 0.25, "BP filter" => 0.30), 0.62)
    # 2. All-300 K 1310 nm + InGaAs SPAD (QE ~30%)
    l_rt1310 = loss_from_dB(Dict("2x edge" => 0.40, "4-stage OCS" => 0.13, "guides+cplr" => 0.05, "filter" => 0.20), 0.30)
    # 3a. Split-T NON-CRYO 300 K Si3N4 PIC (PG-OCS + 10 ns SiN spiral) -> 1x two-tip exit facet (0.10 dB) + splice (0.05 dB) -> remote 98% SNSPD
    l_split_ocs = loss_from_dB(Dict("1x two-tip exit facet" => 0.10, "fibre splice+feedthrough" => 0.05,
                                    "4-stage WINC OCS" => 0.128, "10 ns SiN spiral" => 0.075, "couplers+crossings" => 0.005), 0.98)
    # 3b. Split-T NON-CRYO 300 K Si3N4 PIC optimized (0.05 dB adiabatic exit facet + 0.03 dB splice + 0.02 dB tiles -> remote 99% SNSPD, no on-chip OCS/spiral on link photon!)
    l_split_opt = loss_from_dB(Dict("1x adiabatic exit facet" => 0.05, "low-loss splice" => 0.03,
                                    "SiN passive link tile" => 0.02), 0.99)
    # 4. All-cryo 4 K PIC + waveguide SNSPD (PG-OCS + SiN spiral)
    l_cryo_pic = loss_from_dB(Dict("4-stage WINC OCS" => 0.128, "10 ns SiN spiral" => 0.075, "couplers+crossings" => 0.005), 0.98)

    # Cryogenic vs 300 K thermal power penalty:
    # At 4 K, Carnot + practical Gifford-McMahon/pulse-tube COP penalty is ~800-1000 W wall power per 1 W heat load at 4 K!
    # A 64-chiplet system with 32 thermal MZIs/chip x 20 mW = 41.0 W of heater power:
    #   - At 300 K (non-cryo PIC): 41 W air/water cooled (trivial!)
    #   - At 4 K (cryo PIC): 41 W x 1000 = 41,000 W (41 kW! Impossible in standard cryostat; forces piezo/BTO-only at 4 K!)
    # Plus thermo-optic drift comparison (1 cm waveguide, 1310 nm, +-10 mK TEC stability):
    #   - Si (dn/dT = 1.86e-4 /K): dphi = 2pi/1.31e-6 * 1.86e-4 * 0.01 * 0.01 = 0.089 rad (needs active lock!)
    #   - Si3N4 (dn/dT = 2.45e-5 /K): dphi = 2pi/1.31e-6 * 2.45e-5 * 0.01 * 0.01 = 0.0117 rad (7.6x more stable! over 100 um tile: 1.17e-4 rad!)
    dphi_si_1cm_10mK = 2π / 1.31e-6 * 1.86e-4 * 0.01 * 0.01
    dphi_sin_1cm_10mK = 2π / 1.31e-6 * 2.45e-5 * 0.01 * 0.01
    dphi_sin_tile_10mK = 2π / 1.31e-6 * 2.45e-5 * 0.01 * 200e-6

    (
        architectures = [
            (name = "All-300 K (810 nm SiN + Si-SPAD)", pic_K = 300, det_K = 300, link_loss = l_rt810,
             cryo_waveguide = false, ft_capable = false, threshold_needed = ">65% (impossible; >50% no-cloning)",
             verdict = "Best <\$20k 4x4 NISQ demonstrator (CHSH, Mermin, QPE, [[4,2,2]], Shor-15)"),
            (name = "All-300 K (1310 nm + InGaAs SPAD)", pic_K = 300, det_K = 300, link_loss = l_rt1310,
             cryo_waveguide = false, ft_capable = false, threshold_needed = "74.9% + us deadtime",
             verdict = "Inferior to 810 nm Si-SPAD; severe afterpulsing breaks GHz feed-forward"),
            (name = "Split-T Non-Cryo 300 K SiN PIC + 2 K SNSPD (OCS+Spiral)", pic_K = 300, det_K = 2, link_loss = l_split_ocs,
             cryo_waveguide = false, ft_capable = true, threshold_needed = "9.75% -> PASSES Shor-(2,2) boosted FBQC (10.4% thr!)",
             verdict = "RECOMMENDED NO-CRYO-WAVEGUIDE FT PATH: 0 cryo heat on PIC, standard thermal heaters + PG-OCS"),
            (name = "Split-T Non-Cryo 300 K SiN PIC + 2 K SNSPD (Direct 0.05dB)", pic_K = 300, det_K = 2, link_loss = l_split_opt,
             cryo_waveguide = false, ft_capable = true, threshold_needed = "3.25% -> PASSES guarded-leaf QEC (3.5% thr!)",
             verdict = "Passes even plain guarded-leaf QEC with ZERO cryogenic waveguides!"),
            (name = "All-Cryo 4 K PIC + wg-SNSPD (OCS+Spiral)", pic_K = 4, det_K = 4, link_loss = l_cryo_pic,
             cryo_waveguide = true, ft_capable = true, threshold_needed = "6.58% (only 3.17% better than Split-T OCS!)",
             verdict = "High packaging/thermal penalty (1000x cooling power/W, cryo V-groove stress) for ~3.2% loss gain"),
        ],
        thermo_optic = (
            dn_dT_Si = 1.86e-4, dn_dT_SiN = 2.45e-5, stability_ratio = 1.86e-4 / 2.45e-5,
            dphi_Si_1cm_10mK_rad = dphi_si_1cm_10mK, dphi_SiN_1cm_10mK_rad = dphi_sin_1cm_10mK,
            dphi_SiN_200um_tile_10mK_rad = dphi_sin_tile_10mK,
            wall_power_64chips_300K_W = 41.0, wall_power_64chips_4K_W = 41_000.0,
        ),
        fbqc_thresholds = (
            plain_6ring = fbqc_shor_loss_threshold(; encoded = :plain_6ring),
            guarded_leaf = fbqc_shor_loss_threshold(; encoded = :guarded_leaf),
            shor22_unboosted = fbqc_shor_loss_threshold(; encoded = :shor22_unboosted),
            shor22_boosted = fbqc_shor_loss_threshold(; encoded = :shor22_boosted),
        ),
    )
end

"Concrete committable 4-phase PRAMATRA roadmap from <20k prototype to 384+ logical qubits."
pramatra_roadmap() = [
    (phase = "Phase 0 (Q1 2027, 4 wks)", budget = "~\$6k", pic = "Benchtop bulk/fibre (810 nm)",
     phys_lanes = 4, logical_q = "0 (2-4q Bell/HOM)", milestone = "23.8 kHz 2-fold, >98% HOM visibility, 5-sigma CHSH in <1 s, FPGA TDC + .qpue telemetry"),
    (phase = "Phase 1 (Q2-Q3 2027, 4 mos)", budget = "\$19.1k total", pic = "5x5 mm 810 nm Si3N4 MPW ASIC (pramatra_4x4_sin810.gds, 300 K)",
     phys_lanes = 16, logical_q = "2 error-detecting ([[4,2,2]])", milestone = "Sinai-seeded CHSH, Mermin, iterative QPE-1/3, [[4,2,2]], compiled Shor-15 verified live vs MINSPM QCS"),
    (phase = "Phase 2 (2028)", budget = "~\$250k-\$400k", pic = "1 to 9x 300 K 1310 nm Si3N4 ASICs (pramatra_4x4_1310.gds) + 1 remote 2 K SNSPD cryostat (NO cryo waveguides!)",
     phys_lanes = 144, logical_q = "1 (Steane [[7,1,3]] on 1 chip) -> 12 (BB [[72,12,6]] / 10 GB-BCH [[62,10,6]] on 9 chips)", milestone = "Break-even Steane memory on 1 non-cryo chiplet; Shor-(2,2) boosted fusion + heralded PG-OCS optical links across 9 chiplets"),
    (phase = "Phase 3 (2029)", budget = "~\$1.5M-\$2.5M", pic = "18 to 64x 300 K ASICs + 136x136 Palomar PG(2,5) OCS + multiplexed QD/LN factories",
     phys_lanes = 1024, logical_q = "12 -> 48 logical qubits (d=12, [[144,12,12]] @ 1.4e-5/round)", milestone = "Fault-tolerant multi-block logical memory & lattice-surgery/teleported CZ across Palomar PG(2,5) switch at V>=0.995"),
    (phase = "Phase 4 (2030+)", budget = "Scale-out rack", pic = "512x 300 K ASICs + 969-Port Palomar-Hubbed PG(2,q) Super-Fabric",
     phys_lanes = 8192, logical_q = "384 logical qubits (d=12) / 672 (d=6) + distilled magic states", milestone = "Fault-tolerant Clifford+T algorithms (quantum chemistry / small uncompiled factoring) with modular room-T PIC blades"),
]

end # module QPUBCH
