# Kernels of the TPU tile: ordinary Julia functions. tpu_ref.jl runs them on Int, tpu_rtl.jl binds them to the signals of MealyXLS machines
# (exact widths by type inference, then XLS), so the reference and the hardware come from the same text. Rules of the front end: constant shifts only, no ~.
# BF16: sign, 8 exponent bits, 7 fraction bits. Zero and subnormals are zero, no NaN / Inf (overflow saturates). Accumulator: sign, 10 bit exponent e, 24 bit m,
# value = m 2^(e - 277), m normalised (bit 23 set) or 0.
at(x, c) = x == c
inv(a) = !a
both(a, b) = a && b
and3(a, b, c) = a && b && c
either(a, b) = a || b
lt(a, b) = a < b
sel(g, d, acc) = g ? d : acc
set_clr(set, clr, q) = set ? true : (clr ? false : q)
inc(x) = x + 1
xor2(a, b) = a ⊻ b
add(a, b) = a + b
sat_add(a, b) = a + b > 65535 ? 65535 : a + b
# ---- BF16 fields and product
bf_s(x) = (x >> 15) & 1
bf_e(x) = (x >> 7) & 255
bf_m(x) = ((x >> 7) & 255) == 0 ? 0 : 128 + (x & 127)
exp_sum(ea, eb) = ea + eb
mul8(ma, mb) = ma * mb
prod_m(mp) = mp >= 32768 ? (mp << 8) : (mp << 9)
prod_e(mp, ep) = mp >= 32768 ? ep + 1 : ep
# ---- accumulator: align, add, normalise (three guard bits, then cut)
acc_big(e1, m1, e2, m2) = m2 == 0 || (m1 != 0 && (e1 > e2 || (e1 == e2 && m1 >= m2)))
acc_d(g, e1, e2) = g ? (e1 >= e2 ? e1 - e2 : 31) : (e2 >= e1 ? e2 - e1 : 31)
clip31(d) = d > 31 ? 31 : d
sh1(x, d) = (d & 1) == 1 ? (x >> 1) : x
sh2(x, d) = (d & 2) == 2 ? (x >> 2) : x
sh4(x, d) = (d & 4) == 4 ? (x >> 4) : x
sh8(x, d) = (d & 8) == 8 ? (x >> 8) : x
sh16(x, d) = (d & 16) == 16 ? (x >> 16) : x
shr31(x, d) = sh16(sh8(sh4(sh2(sh1(x, d), d), d), d), d)
acc_raw(mb, ms, same) = same ? (mb << 3) + ms : (mb << 3) - ms
top28(x) = x < 0 ? 0 : (x & 268435455)
n16(x) = x < 4096 ? ((x & 4095) << 16) : x
n8(x) = x < 1048576 ? ((x & 1048575) << 8) : x
n4(x) = x < 16777216 ? ((x & 16777215) << 4) : x
n2(x) = x < 67108864 ? ((x & 67108863) << 2) : x
n1(x) = x < 134217728 ? ((x & 134217727) << 1) : x
z16(x) = x < 4096 ? 16 : 0
z8(x) = x < 1048576 ? 8 : 0
z4(x) = x < 16777216 ? 4 : 0
z2(x) = x < 67108864 ? 2 : 0
z1(x) = x < 134217728 ? 1 : 0
sum5(a, b, c, d, e) = a + b + c + d + e
acc_e(e, lz, raw) = raw == 0 || e + 1 <= lz ? 0 : e + 1 - lz
acc_m(x, e, lz, raw) = raw == 0 || e + 1 <= lz ? 0 : (x >> 4)
# ---- accumulator -> BF16, nearest, ties to even
rnd8(m) = ((m & 65535) > 32768 || ((m & 65535) == 32768 && ((m >> 16) & 1) == 1)) ? (m >> 16) + 1 : (m >> 16)
bf_pack(s, e, q) = (q >= 256 ? (e < 127 ? 0 : (e >= 381 ? 32639 : ((e - 126) << 7))) : (q == 0 || e <= 127 ? 0 : (e >= 382 ? 32639 : ((e - 127) << 7) + (q - 128)))) + (s ? 32768 : 0)
# ---- softmax of a row: x / 2 as Q6.10, 2^-(max - x) log2 e as Q0.16, normalised by the sum
fix_u(e, m) = m == 0 ? 0 : (e >= 132 ? 32767 : (e >= 125 ? fix_l(m, e - 125) : (e <= 117 ? 0 : shr31(m, 125 - e))))
fix_l(m, k) = k == 0 ? m : k == 1 ? (m << 1) : k == 2 ? (m << 2) : k == 3 ? (m << 3) : k == 4 ? (m << 4) : k == 5 ? (m << 5) : (m << 6)
fix_s(s, u) = s == 1 ? 0 - u : u
max2(a, b) = a > b ? a : b
sub(a, b) = a - b
log2e(d) = d < 0 ? 0 : (d * 1477) >> 10
hi5(t) = (t >> 5) & 31
lo5(t) = t & 31
expq(a, b, t) = t >= 17408 ? 0 : shr31((a * b) >> 16, (t >> 10) & 31)
div_r(rem, d) = rem >= d ? ((rem - d) << 1) : (rem << 1)
div_b(rem, d) = rem >= d
q_n8(x) = x < 512 ? (x & 511) << 8 : x
q_n4(x) = x < 8192 ? (x & 8191) << 4 : x
q_n2(x) = x < 32768 ? (x & 32767) << 2 : x
q_n1(x) = x < 65536 ? (x & 65535) << 1 : x
q_z(x, y, z, w) = (x < 512 ? 8 : 0) + (y < 8192 ? 4 : 0) + (z < 32768 ? 2 : 0) + (w < 65536 ? 1 : 0)
q_rnd(x) = ((x & 511) > 256 || ((x & 511) == 256 && ((x >> 9) & 1) == 1)) ? (x >> 9) + 1 : (x >> 9)
q_bf(q, lz, n) = n == 0 ? 0 : (q >= 256 ? ((128 - lz) << 7) : ((127 - lz) << 7) + (q - 128))
# ---- link: parity of a masked word (all check bits and the CRC are such sums), correction, CRC
par32(x) = par16(x ⊻ (x >> 16))
par16(x) = par8(x ⊻ (x >> 8))
par8(x) = par4(x ⊻ (x >> 4))
par4(x) = par2(x ⊻ (x >> 2))
par2(x) = (x ⊻ (x >> 1)) & 1
lin2(x, y, mx, my) = par32((x & mx) ⊻ (y & my))
lin3(c, x, y, mc, mx, my) = par32((x & mx) ⊻ (y & my) ⊻ (c & mc))
synd(a, b) = a ⊻ b
odd8(s) = par8(s) == 1
is0(s) = s == 0
