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
using ..QPUQEC: Code, k_logical, logical_failure_noisy, chip_partition_mincut, seam_links, distilled_sign, distance_bound

export gf2_poly_mul, gf2_poly_mod, gf2_poly_div, gf2_poly_gcd, gf2_poly_recip,
       bch_generator, is_dual_containing, qbch_css, ea_qbch_params,
       gb_bch_code, concat_bch_failure, concat_bch_noisy_outer, hgp_code,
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
Consumes c = rank_GF2(H * H^T) pre-shared ebits (Bob's c ebit halves must be stored fault-tolerantly!)
and encodes k_ea = 2*k_cl - n + c logical qubits (Brun-Devetak-Hsieh 2006 / Wilde-Brun 2008).
Reports BOTH data-side check weight (`w_check`) and extended total check weight including Bob's ebit support (`w_check_total`)."""
function ea_qbch_params(m::Int, delta::Int)
    b = bch_generator(m, delta)
    H = cyclic_parity_matrix(b.n, b.g; sparse_dual = true)
    G_symp = (H * transpose(H)) .% 2
    c = gf2_rank(G_symp)
    k_ea = 2 * b.k_cl - b.n + c
    w_c = maximum(sum(H; dims = 2))
    # Any row involved in a nonzero off-diagonal commutator requires >=1 extra Pauli support on Bob's c ebits (worst-case up to +c)
    noncomm_rows = count(i -> any(G_symp[i, j] == 1 for j in 1:size(G_symp, 2)), 1:size(G_symp, 1))
    w_tot_min = c == 0 ? w_c : w_c + 1
    w_tot_max = c == 0 ? w_c : w_c + min(c, noncomm_rows > 0 ? c : 0)
    (m = m, n = b.n, k_ea = k_ea, d = b.d_bch, c_ebits = c, r = b.r,
     dual_containing = b.dual_containing, w_check = w_c, w_check_total_range = (w_tot_min, w_tot_max),
     lanes_per_logical = k_ea > 0 ? (b.n + 2b.r + c) / k_ea : Inf)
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

"Tight upper bound on CSS distance (both X and Z logicals) using QPUQEC.distance_bound across randomized column-permuted RREFs."
estimate_distance(c::Code; trials::Int = 120, seed::Int = 7) = distance_bound(c; tries = trials, seed = seed)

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
        d_ = estimate_distance(c0; trials = 40, seed = rand(rng, 1:10^6))
        if d_ > best_d || (d_ == best_d && best_code !== nothing && k_ > k_logical(best_code))
            best_d = d_; best_pair = (t1, t2)
            best_code = Code("GB-BCH [[$(2N),$k_,<=$d_]]", Bool.(HX), Bool.(HZ), d_)
        end
    end
    # Refine distance bound on the winning code with high-precision randomized information-set search (both X and Z)
    best_d = estimate_distance(best_code; trials = 400, seed = seed + 1000)
    k_ = k_logical(best_code)
    best_code = Code("GB-BCH [[$(2N),$k_,<=$best_d]]", best_code.HX, best_code.HZ, best_d)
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

"""concat_bch_failure(p_inner, n_out, t_out) -> Float64: idealized analytical lower bound on outer t-error-correcting BCH block failure
assuming perfect noiseless outer syndrome extraction (no outer ancilla overhead, hook errors, or inter-chip seam noise)."""
function concat_bch_failure(p_inner::Real, n_out::Int, t_out::Int)
    p = clamp(Float64(p_inner), 0.0, 1.0)
    # Probability > t_out inner blocks fail out of n_out
    s = 0.0
    for j in (t_out + 1):n_out
        s += Float64(binomial(big(n_out), j)) * p^j * (1 - p)^(n_out - j)
    end
    clamp(s, 0.0, 1.0)
end

"""concat_bch_noisy_outer(p_inner_block, n_out, r_out, w_out, t_out; p_seam = 2.1e-4) -> NamedTuple:
Realistic concatenated Steane x Outer BCH estimate accounting for:
  1. Full 3-round inner Steane block error `p_inner_block` per outer QEC cycle (not 1/3 round!),
  2. Additional encoded Steane ancilla chiplets required to measure outer checks (`ancilla_chips = 2 * r_out`),
  3. Inter-chip transversal CNOT seam noise accumulated over weight-`w_out` outer checks (~ w_out/2 logical seam touches per data block)."""
function concat_bch_noisy_outer(p_inner_block::Real, n_out::Int, r_out::Int, w_out::Int, t_out::Int; p_seam::Real = 2.1e-4)
    # Effective per-outer-block error combining inner 3-round logical failure + transversal seam error across outer checks
    # Each data chiplet participates in ~ 2*r_out*w_out/n_out outer checks (X + Z) using 7-qubit transversal CNOTs
    # A Steane transversal CNOT fails logically if >=2 of 7 distilled seams fail (~ 21 * p_seam^2)
    checks_per_data = (2 * r_out * w_out) / n_out
    p_trans_cnot = 21.0 * Float64(p_seam)^2
    p_eff = clamp(1.0 - (1.0 - Float64(p_inner_block)) * (1.0 - p_trans_cnot)^checks_per_data, 0.0, 1.0)
    # Account for outer syndrome measurement failure (d_out repeated outer rounds approximated conservatively by factor 2)
    p_block = clamp(1.0 - (1.0 - concat_bch_failure(p_eff, n_out, t_out))^2, 0.0, 1.0)
    (p_eff_inner = p_eff, p_fail_realistic = p_block, data_chips = n_out, ancilla_chips = 2 * r_out,
     total_chips = n_out + 2 * r_out, total_lanes = 16 * (n_out + 2 * r_out))
end

# ==============================================================================
# 3. Extended Large-Scale Palomar-Class PG(2,q) OCS Scale-Out Engineering
# ==============================================================================
"""palomar_scaleout_tiers() -> Vector{NamedTuple}: concrete system-level scaling from 1 PRAMATRA 4x4 chiplet
(16 lanes) up to a 969-port Palomar-hubbed PG(2,q) super-fabric (512 chiplets, 8,192 physical lanes),
using exact PG-OCS parameters from LaTeX/pg_ocs.tex (136x136 PG(2,5) @ 2.19 dB; 969-port PG(2,q) @ 1 hub/path).
Heater power reflects physical Si3N4 thermo-optic scaling (dn/dT = 2.45e-5/K): standard trenched TiN heaters
dissipate ~75 mW avg/MZI (P_pi ~ 150 mW -> 2.4 W/chip), while undercut/suspended heaters reach ~20 mW avg/MZI (0.64 W/chip)."""
function palomar_scaleout_tiers()
    # Target on-chip merge = 1e-4 (required for 2-to-1 distillation to beat 0.28% seams; at V=0.995 direct heralded seams outperform distillation!)
    p_dist = distilled_sign(0.0028, 1e-4)
    tiers = [
        (tier = "T0: Single 4x4 Chiplet", chiplets = 1, lanes = 16, ocs_fabric = "On-chip 4-stage WINC (16x16)",
         ocs_ports = 16, ocs_loss_dB = 0.13, best_code = "Steane [[7,1,3]] (BCH m=3)",
         logical_d3_6 = 1, logical_d12 = 0, lanes_per_k = 13.0, p_logical_round = 7.67e-3,
         pic_heater_W = 2.4, pic_heater_undercut_W = 0.64, rack_units = "Desktop / 1U", cost_class = "\$19.4k (810nm 2-ph) / ~\$180k (1310nm cryo-det)"),
        (tier = "T1: 9-Chiplet Cluster", chiplets = 9, lanes = 144, ocs_fabric = "Single PG(2,3) 13-hub WINC OCS",
         ocs_ports = 36, ocs_loss_dB = 1.45, best_code = "Bicycle [[72,12,6]] / GB-BCH [[62,10,<=6]]",
         logical_d3_6 = 12, logical_d12 = 0, lanes_per_k = 12.0, p_logical_round = 5.42e-4,
         pic_heater_W = 21.6, pic_heater_undercut_W = 5.8, rack_units = "2U Chassis", cost_class = "1 compact SNSPD cryostat + 9 RT PICs"),
        (tier = "T2: 18-Chiplet FT Block", chiplets = 18, lanes = 288, ocs_fabric = "Partial Palomar PG(2,5) OCS (36/136 ports)",
         ocs_ports = 72, ocs_loss_dB = 2.19, best_code = "Bicycle [[144,12,12]] (target m=1e-4 distilled)",
         logical_d3_6 = 24, logical_d12 = 12, lanes_per_k = 24.0, p_logical_round = 1.39e-5,
         pic_heater_W = 43.2, pic_heater_undercut_W = 11.5, rack_units = "4U Rack", cost_class = "1 Palomar OCS + 18 RT PICs + SNSPD bank"),
        (tier = "T3: 64-Chiplet Palomar Drawer", chiplets = 64, lanes = 1024, ocs_fabric = "Full 136x136 Palomar PG(2,5) OCS (2 trunks/chip)",
         ocs_ports = 136, ocs_loss_dB = 2.19, best_code = "4x [[144,12,12]] or 7x [[72,12,6]]",
         logical_d3_6 = 84, logical_d12 = 48, lanes_per_k = 21.3, p_logical_round = 1.39e-5,
         pic_heater_W = 153.6, pic_heater_undercut_W = 41.0, rack_units = "8U Half-Rack", cost_class = "1x 136-port Palomar OCS + 64 RT PICs"),
        (tier = "T4: 128-Chiplet Dual-Palomar", chiplets = 128, lanes = 2048, ocs_fabric = "Dual 136x136 Palomar PG(2,5) + Baer Interleave",
         ocs_ports = 272, ocs_loss_dB = 2.19, best_code = "8x [[144,12,12]] (or Concat Steane x BCH)",
         logical_d3_6 = 168, logical_d12 = 96, lanes_per_k = 21.3, p_logical_round = 1.39e-5,
         pic_heater_W = 307.2, pic_heater_undercut_W = 82.0, rack_units = "16U Rack", cost_class = "2x 136-port Palomar OCS + 128 RT PICs"),
        (tier = "T5: 512-Chiplet PG(2,q) Super-Fabric", chiplets = 512, lanes = 8192, ocs_fabric = "969-Port Palomar-Hubbed PG(2,q) (1 hub/path!)",
         ocs_ports = 969, ocs_loss_dB = 2.40, best_code = "32x [[144,12,12]] + Distilled Magic-State Factory",
         logical_d3_6 = 672, logical_d12 = 384, lanes_per_k = 21.3, p_logical_round = 1.39e-5,
         pic_heater_W = 1228.8, pic_heater_undercut_W = 328.0, rack_units = "2 Full 42U Racks", cost_class = "969-port PG(2,q) OCS + 512 RT PICs"),
    ]
    (p_dist_seam = p_dist, tiers = tiers)
end

# ==============================================================================
# 4. Non-Cryogenic (300 K) PIC Implications & Split-Temperature Physics
# ==============================================================================
"""fbqc_shor_loss_threshold(; encoded) -> Float64: analytical pure-loss (zero Pauli/visibility error) per-photon erasure
threshold for 6-ring FBQC with Shor-(m, n) parity encoding (Bartolucci et al., Nat. Commun. 2023, Table 1 / Fig. 4).
Plain 6-ring boosted: 2.7%; PRAMATRA guarded-leaf: 3.5%; Shor-(2,2) 24-photon resource state: 7.5% unboosted / 10.4% boosted (PNR).
Note: All thresholds drop substantially once finite HOM visibility (V < 1) and multi-pair noise are included."""
fbqc_shor_loss_threshold(; encoded::Symbol = :plain_6ring) =
    encoded === :plain_6ring ? 0.027 :
    encoded === :guarded_leaf ? 0.035 :
    encoded === :shor22_unboosted ? 0.075 :
    encoded === :shor22_boosted ? 0.104 :
    throw(ArgumentError("unknown encoding: $encoded"))

"""non_cryo_pic_analysis() -> NamedTuple: physical and systems trade-off analysis of avoiding cryogenic waveguides
by keeping the PRAMATRA PIC at 300 K (room temperature).
Distinguishes clearly between:
  - Chip-to-detector link loss (excluding upstream source heralding & multiplexing switch tree), AND
  - End-to-end source-to-detector loss (including realistic ~0.50 dB source filter + multiplexing switch tree!).
Also compares demonstrated chip-to-fibre coupling (0.24 dB, PsiQuantum 2024) against aspirational adiabatic tapers (0.05-0.10 dB),
and accounts honestly for Si3N4's 7.6x lower dn/dT (higher P_pi ~ 150 mW standard / 40 mW undercut) and 1.5 m spiral drift (1.76 rad at +-10 mK)."""
function non_cryo_pic_analysis()
    loss_from_dB(dBs, det_qe) = 1.0 - det_qe * prod(10.0^(-v / 10.0) for v in values(dBs))
    # 1. All-300 K 810 nm Si3N4 + Si-SPAD
    l_rt810 = loss_from_dB(Dict("2x edge" => 1.60, "4-stage OCS" => 0.40, "guides+cplr" => 0.25, "BP filter" => 0.30), 0.62)
    # 2. All-300 K 1310 nm + InGaAs SPAD (QE ~30%)
    l_rt1310 = loss_from_dB(Dict("2x edge" => 0.40, "4-stage OCS" => 0.13, "guides+cplr" => 0.05, "filter" => 0.20), 0.30)
    # 3a. Split-T NON-CRYO 300 K Si3N4 PIC (OCS+Spiral, aspirational 0.10 dB two-tip exit -> 98% remote SNSPD)
    l_split_ocs = loss_from_dB(Dict("1x two-tip exit facet" => 0.10, "fibre splice+feedthrough" => 0.05,
                                    "4-stage WINC OCS" => 0.128, "10 ns SiN spiral" => 0.075, "couplers+crossings" => 0.005), 0.98)
    # 3b. Split-T NON-CRYO 300 K Si3N4 PIC (Demonstrated 0.24 dB exit + 0.05 dB splice + 0.50 dB source/mux -> 95% system SNSPD)
    l_split_demo_e2e = loss_from_dB(Dict("1x demonstrated exit facet" => 0.24, "fibre splice+feedthrough" => 0.05,
                                         "source filter + mux tree" => 0.50, "4-stage WINC OCS" => 0.128,
                                         "couplers+crossings" => 0.02), 0.95)
    # 3c. Split-T NON-CRYO 300 K Si3N4 PIC aspirational direct (0.05 dB adiabatic exit + 0.03 dB splice + 0.02 dB tiles -> 99% SNSPD, chip-to-det only)
    l_split_opt = loss_from_dB(Dict("1x adiabatic exit facet" => 0.05, "low-loss splice" => 0.03,
                                    "SiN passive link tile" => 0.02), 0.99)
    # 4. All-cryo 4 K PIC + waveguide SNSPD (OCS+Spiral, chip-to-det only)
    l_cryo_pic = loss_from_dB(Dict("4-stage WINC OCS" => 0.128, "10 ns SiN spiral" => 0.075, "couplers+crossings" => 0.005), 0.98)
    # End-to-end loss adding ~0.50 dB source/mux overhead to Split-T OCS (aspirational) and All-Cryo
    l_split_ocs_e2e = 1.0 - (1.0 - l_split_ocs) * 10.0^(-0.50 / 10.0)
    l_cryo_pic_e2e  = 1.0 - (1.0 - l_cryo_pic)  * 10.0^(-0.50 / 10.0)

    # Thermo-optic stability & heater power (physically consistent with Si3N4 dn/dT = 2.45e-5/K):
    dphi_si_1cm_10mK = 2π / 1.31e-6 * 1.86e-4 * 0.01 * 0.01
    dphi_sin_1cm_10mK = 2π / 1.31e-6 * 2.45e-5 * 0.01 * 0.01
    dphi_sin_tile_10mK = 2π / 1.31e-6 * 2.45e-5 * 0.01 * 200e-6
    dphi_sin_15m_10mK = 2π / 1.31e-6 * 2.45e-5 * 0.01 * 1.50 # 1.5 m = 10 ns delay spiral (1.76 rad! must be common-mode balanced or locked!)

    # 64 chiplets x 32 MZIs = 2,048 heaters:
    # - Standard trenched Si3N4 TiN heaters (P_pi ~ 150 mW, avg 75 mW): 153.6 W at 300 K vs ~153.6 kW wall power at 4 K (1000x COP)
    # - Undercut/suspended Si3N4 heaters (P_pi ~ 40 mW, avg 20 mW): 41.0 W at 300 K vs ~41.0 kW wall power at 4 K
    (
        architectures = [
            (name = "All-300 K (810 nm SiN + Si-SPAD)", pic_K = 300, det_K = 300, link_loss = l_rt810, e2e_loss = l_rt810,
             cryo_waveguide = false, ft_capable = false, threshold_needed = "65.5% (>50% no-cloning; NISQ demo only)",
             verdict = "Best <\$20k 2-photon room-T demonstrator (CHSH, HOM, dual-rail MZI)"),
            (name = "All-300 K (1310 nm + InGaAs SPAD)", pic_K = 300, det_K = 300, link_loss = l_rt1310, e2e_loss = l_rt1310,
             cryo_waveguide = false, ft_capable = false, threshold_needed = "74.9% + us deadtime (unusable for QEC)",
             verdict = "Inferior to 810 nm Si-SPAD; severe afterpulsing breaks GHz feed-forward"),
            (name = "Split-T 300 K SiN + 2 K SNSPD (Demo 0.24dB + Mux)", pic_K = 300, det_K = 2, link_loss = l_split_demo_e2e, e2e_loss = l_split_demo_e2e,
             cryo_waveguide = false, ft_capable = false, threshold_needed = "23.3% end-to-end (above 10.4% FBQC; needs lower mux/facet loss)",
             verdict = "Honest near-term baseline with demonstrated 0.24 dB facets & 0.5 dB source/mux"),
            (name = "Split-T Non-Cryo 300 K SiN PIC + 2 K SNSPD (OCS+Spiral)", pic_K = 300, det_K = 2, link_loss = l_split_ocs, e2e_loss = l_split_ocs_e2e,
             cryo_waveguide = false, ft_capable = true, threshold_needed = "9.75% chip-det (19.6% w/ 0.5dB mux); chip-det <10.4% pure-loss Shor-(2,2) FBQC",
             verdict = "Aspirational no-cryo-WG path: requires integrated low-loss sources + 24-ph Shor-(2,2) PNR FBQC"),
            (name = "Split-T Non-Cryo 300 K SiN PIC + 2 K SNSPD (Direct 0.05dB)", pic_K = 300, det_K = 2, link_loss = l_split_opt, e2e_loss = 1.0 - (1.0 - l_split_opt) * 10.0^(-0.50 / 10.0),
             cryo_waveguide = false, ft_capable = true, threshold_needed = "3.25% chip-det (aspirational 0.05dB taper + 99% SNSPD, excl. source/mux)",
             verdict = "Upper-bound physical limit for chip-to-detector link without cryo waveguides"),
            (name = "All-Cryo 4 K PIC + wg-SNSPD (OCS+Spiral)", pic_K = 4, det_K = 4, link_loss = l_cryo_pic, e2e_loss = l_cryo_pic_e2e,
             cryo_waveguide = true, ft_capable = true, threshold_needed = "6.58% chip-det (16.7% w/ 0.5dB mux); saves 3.17% over Split-T OCS",
             verdict = "High packaging/thermal penalty (1000x cooling power/W, cryo V-groove stress) for ~3.2% loss gain"),
        ],
        thermo_optic = (
            dn_dT_Si = 1.86e-4, dn_dT_SiN = 2.45e-5, stability_ratio = 1.86e-4 / 2.45e-5,
            dphi_Si_1cm_10mK_rad = dphi_si_1cm_10mK, dphi_SiN_1cm_10mK_rad = dphi_sin_1cm_10mK,
            dphi_SiN_200um_tile_10mK_rad = dphi_sin_tile_10mK,
            dphi_SiN_150cm_10mK_rad = dphi_sin_15m_10mK,
            sin_Ppi_standard_mW = 150.0, sin_Ppi_undercut_mW = 40.0,
            wall_power_64chips_300K_W = 153.6, wall_power_64chips_4K_W = 153_600.0,
            wall_power_64chips_undercut_300K_W = 41.0, wall_power_64chips_undercut_4K_W = 41_000.0,
        ),
        fbqc_thresholds = (
            plain_6ring = fbqc_shor_loss_threshold(; encoded = :plain_6ring),
            guarded_leaf = fbqc_shor_loss_threshold(; encoded = :guarded_leaf),
            shor22_unboosted = fbqc_shor_loss_threshold(; encoded = :shor22_unboosted),
            shor22_boosted = fbqc_shor_loss_threshold(; encoded = :shor22_boosted),
        ),
    )
end

"Concrete committable 4-phase PRAMATRA roadmap from <20k 2-photon prototype to 384+ logical qubits."
pramatra_roadmap() = [
    (phase = "Phase 0 (Q1 2027, 4 wks)", budget = "~\$11k", pic = "Benchtop bulk/fibre (810 nm, 1x ppKTP + 4-ch reach-through Si-SPAD)",
     phys_lanes = 4, logical_q = "0 (2-photon Bell/HOM)", milestone = "23.8 kHz 2-fold, >98% single-pair HOM visibility, 5-sigma CHSH in <0.1 s, FPGA TDC + .qpue telemetry"),
    (phase = "Phase 1A (Q2-Q3 2027, 4 mos)", budget = "\$19.4k total", pic = "5x5 mm passive 810 nm Si3N4 MPW ASIC (pramatra_4x4_sin810.gds, TiN heaters, 300 K)",
     phys_lanes = 16, logical_q = "0 (2-photon programmable PIC)", milestone = "On-chip 4x4 Benes WINC switch, FDTD link-tile HOM dip, CHSH, dual-rail MZI tomography vs MINSPM"),
    (phase = "Phase 1B (Q4 2027, +\$95k)", budget = "~\$115k cum.", pic = "Add sub-ps mode-locked 405 nm pump + 2nd ppKTP + 8-16x reach-through Si-SPAD + fast EOM",
     phys_lanes = 16, logical_q = "2 error-detecting ([[4,2,2]])", milestone = "Bandwidth-matched >96% heralded purity for 4-photon Mermin, QPE-1/3, [[4,2,2]], compiled Shor-15"),
    (phase = "Phase 2 (2028)", budget = "~\$350k-\$600k", pic = "1 to 9x 300 K 1310 nm ASICs (pramatra_4x4_1310.gds) + PNR SNSPD cryostat (NO cryo waveguides!)",
     phys_lanes = 144, logical_q = "1 (Steane [[7,1,3]]) -> 10-12 (BB/GB-BCH)", milestone = "PNR Grice 75% fusion, break-even Steane memory, heralded PG-OCS/MEMS links across 9 chiplets"),
    (phase = "Phase 3-4 (2029-2030+)", budget = "Rack scale", pic = "18 to 512x 300 K ASICs + Palomar PG(2,q) OCS + deterministic emitter / Shor-(2,2) factories",
     phys_lanes = 8192, logical_q = "12 -> 384 (d=12) / 672 (d=6)", milestone = "Multi-block FT memory (m<=1e-4 or deterministic emitters) + distilled magic-state factory"),
]

end # module QPUBCH
