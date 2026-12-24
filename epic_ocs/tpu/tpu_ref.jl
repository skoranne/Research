# Reference of the TPU tile in Julia: the kernels on Int, frames, operations. The numbers are judged against Float64 in tpu_check.jl.
module TK; include("tpu_kernels.jl"); include("tpu_tables.jl"); end
include("tpu_code.jl")
bf16(x::Real) = (b = reinterpret(UInt32, Float32(x)); r = (b >> 16) + ((b & 0xffff) > 0x8000 || ((b & 0xffff) == 0x8000 && isodd(b >> 16)) ? 1 : 0); Int(r))
real16(x::Integer) = Float64(reinterpret(Float32, UInt32(x) << 16))
function acc_add(A, a, b; mul = TK.mul8)
    s1, e1, m1 = A; mp = mul(TK.bf_m(a), TK.bf_m(b)); s2 = TK.bf_s(a) ⊻ TK.bf_s(b); ep = TK.exp_sum(TK.bf_e(a), TK.bf_e(b)); m2 = TK.prod_m(mp); e2 = TK.prod_e(mp, ep)
    acc_core(s1, e1, m1, s2, e2, m2)
end
function acc_core(s1, e1, m1, s2, e2, m2)
    g = TK.acc_big(e1, m1, e2, m2); d = TK.clip31(TK.acc_d(g, e1, e2)); mb, ms = g ? (m1, m2) : (m2, m1); eb = g ? e1 : e2; sb = g ? s1 : s2
    raw = TK.top28(TK.acc_raw(mb, TK.shr31(ms << 3, d), s1 == s2)); x1 = TK.n16(raw); x2 = TK.n8(x1); x3 = TK.n4(x2); x4 = TK.n2(x3); x5 = TK.n1(x4)
    lz = TK.sum5(TK.z16(raw), TK.z8(x1), TK.z4(x2), TK.z2(x3), TK.z1(x4)); (raw == 0 ? 0 : sb, TK.acc_e(eb, lz, raw), TK.acc_m(x5, eb, lz, raw))
end
to_bf((s, e, m)) = TK.bf_pack(s == 1, e, TK.rnd8(m))
matmul(A, B; mul = TK.mul8) = [to_bf(foldl((c, k) -> acc_add(c, A[i, k], B[k, j]; mul = mul), 1:4; init = (0, 0, 0))) for i in 1:4, j in 1:4]
function softrow(x)
    f = [TK.fix_s(TK.bf_s(v), TK.fix_u(TK.bf_e(v), TK.bf_m(v))) for v in x]; mx = foldl(TK.max2, f); p = [(t = TK.log2e(mx - v); TK.expq(TK.exp_a(TK.hi5(t)), TK.exp_b(TK.lo5(t)), t)) for v in f]; S = sum(p)
    map(p) do v; q = 0; r = v; for _ in 1:17; q = 2q + TK.div_b(r, S); r = TK.div_r(r, S); end
        a = TK.q_n8(q); b = TK.q_n4(a); c = TK.q_n2(b); d = TK.q_n1(c); TK.q_bf(TK.q_rnd(d), TK.q_z(q, a, b, c), q); end
end
softmax4(X) = reduce(vcat, [permutedims(softrow(X[i, :])) for i in 1:4])
# frames: start symbol 15, then 6 words of 72 bits (64 data, 8 check), 4 bits per symbol (one per wavelength), most significant first
const OPS = Dict(:load => 0, :mul => 1, :softmax => 2, :answer => 3, :echo => 5); const OPN = Dict(v => string(k) for (k, v) in OPS)
"Header: destination and operation of this hop, then of up to three more (the way through the switch), 7 bits each from bit 45 down."
function header(src, tag, hops)
    h = UInt64(hops[1][1]) << 61 | UInt64(src) << 58 | UInt64(tag) << 50 | UInt64(OPS[hops[1][2]]) << 46; for (i, (d, o)) in enumerate(hops[2:end]); h |= UInt64(d << 4 | OPS[o]) << (46 - 7i); end; h
end
row64(M, i) = foldl((a, v) -> a << 16 | UInt64(v), M[i, :]; init = UInt64(0))
words(h, M; corr = 0) = (w = [h; [row64(M, i) for i in 1:4]]; c = foldl(crc_word, w; init = 0xffff); [w; UInt64(corr) << 16 | UInt64(c)])
symbols(w) = [15; [Int((((UInt128(d) << 8) | ecc(d)) >> 4i) & 15) for d in w for i in 17:-1:0]]
"Decode 108 symbols after a start symbol, written on its own: nothing or the content."
function deframe(sy)
    w = UInt64[]; st = Int[]; for k in 0:5; v = foldl((a, s) -> a << 4 | UInt128(s), sy[18k+1:18k+18]; init = UInt128(0)); d, s = secded(UInt64(v >> 8), Int(v & 0xff)); push!(w, d); push!(st, s); end
    ok = all(<(2), st) && Int(w[6] & 0xffff) == foldl(crc_word, w[1:5]; init = 0xffff); h = w[1]
    (ok = ok, dst = Int(h >> 61), src = Int(h >> 58 & 7), tag = Int(h >> 50 & 255), op = Int(h >> 46 & 15), fixed_here = count(==(1), st), fixed_before = Int(w[6] >> 16 & 0xffff), M = [Int(w[i+1] >> (16 * (4 - j)) & 0xffff) for i in 1:4, j in 1:4])
end
