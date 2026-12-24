# RTL of the TPU tile with JuliaXLS (MealyXLS machines), 4 x 4 output-stationary systolic array of BF16.
#   julia --project=$HOME/GITHUB/bsc_julia tpu_rtl.jl OUTDIR [electronic|optical]
# machines: tpu_mul8 (mantissa multiplier, one clock), tpu_pe (processing element without its multiplier), tpu_ctl (link, buffers, sequencer, softmax).
# The optical clone leaves tpu_mul8 out: its 16 multipliers are light (optical_mul8, latency 4 clocks); everything else is generated from the same text.
using JuliaXLS, JuliaXLS.MealyXLS
include("tpu_code.jl")
const KERN = read(joinpath(@__DIR__, "tpu_kernels.jl"), String) * "\n" * read(joinpath(@__DIR__, "tpu_tables.jl"), String)
c(v, w) = MConst(v, w); const ONE = MConst(1, 1); const NUL = MConst(0, 1)
mutable struct MK; m::Machine; uid::Int; end
(k::MK)(fn::Symbol, a...) = mlet!(k.m, Symbol(:w, k.uid += 1), fn, a...)
width(k, s) = signal_type(k.m, s).w
fit(k, s, w) = width(k, s) >= w ? (width(k, s) == w ? s : MSlice(s isa Symbol ? s : named(k, s), w - 1, 0)) : MCat(MConst(0, w - width(k, s)), s)
named(k, x) = k(:sel, ONE, x, x)
reg!(k, n, w, nxt; init = 0) = (n in (s[1] for s in k.m.states) || mstate!(k.m, n, w; init = init); mnext!(k.m, n, fit(k, nxt, w)); n)
function mul8()
    m = Machine("tpu_mul8", KERN); k = MK(m, 0); minput!(m, :a, 8); minput!(m, :b, 8); reg!(k, :p, 16, k(:mul8, :a, :b)); moutput!(m, :mp, 16, :p); m
end
"Processing element: a goes right, b goes down, one register each; the mantissas leave to the multiplier, whose product comes back `lat` clocks later."
function pe(lat)
    m = Machine("tpu_pe", KERN); k = MK(m, 0); for n in (:a, :b); minput!(m, n, 16); end; minput!(m, :clr, 1); minput!(m, :mp, 16)
    reg!(k, :a_q, 16, :a); reg!(k, :b_q, 16, :b); moutput!(m, :a_out, 16, :a_q); moutput!(m, :b_out, 16, :b_q)
    moutput!(m, :ma, 8, fit(k, k(:bf_m, :a), 8)); moutput!(m, :mb, 8, fit(k, k(:bf_m, :b), 8))
    s = MSlice(named(k, k(:xor2, MSlice(:a, 15, 15), MSlice(:b, 15, 15))), 0, 0); e = fit(k, k(:exp_sum, MSlice(:a, 14, 7), MSlice(:b, 14, 7)), 9)
    for i in 1:lat; mstate!(m, Symbol(:s, i), 1); mstate!(m, Symbol(:e, i), 9); end
    for i in 1:lat; mnext!(m, Symbol(:s, i), i == 1 ? s : Symbol(:s, i - 1)); mnext!(m, Symbol(:e, i), i == 1 ? e : Symbol(:e, i - 1)); end
    m2 = fit(k, k(:prod_m, :mp), 24); e2 = fit(k, k(:prod_e, :mp, Symbol(:e, lat)), 10); s2 = Symbol(:s, lat); m2 = named(k, m2); e2 = named(k, e2)
    mstate!(m, :As, 1); mstate!(m, :Ae, 10); mstate!(m, :Am, 24)
    g = k(:acc_big, :Ae, :Am, e2, m2); d = named(k, fit(k, k(:clip31, k(:acc_d, g, :Ae, e2)), 5)); mb = k(:sel, g, :Am, m2); ms = k(:sel, g, m2, :Am); eb = k(:sel, g, :Ae, e2); sb = k(:sel, g, :As, s2)
    x = named(k, MCat(ms, c(0, 3))); for f in (:sh1, :sh2, :sh4, :sh8, :sh16); x = k(f, x, d); end
    raw = named(k, fit(k, k(:top28, k(:acc_raw, mb, x, k(:at, :As, s2))), 28)); nx(f, v) = named(k, fit(k, k(f, v), 28)); x1 = nx(:n16, raw); x2 = nx(:n8, x1); x3 = nx(:n4, x2); x4 = nx(:n2, x3); x5 = nx(:n1, x4)
    lz = named(k, fit(k, k(:sum5, k(:z16, raw), k(:z8, x1), k(:z4, x2), k(:z2, x3), k(:z1, x4)), 5))
    zero(w, v) = k(:sel, :clr, c(0, w), named(k, fit(k, v, w)))
    mnext!(m, :As, zero(1, k(:sel, k(:is0, raw), c(0, 1), sb))); mnext!(m, :Ae, zero(10, k(:acc_e, eb, lz, raw))); mnext!(m, :Am, zero(24, k(:acc_m, x5, eb, lz, raw)))
    moutput!(m, :acc, 35, MCat(:As, :Ae, :Am)); m
end
function ctl(lat)
    m = Machine("tpu_ctl", KERN); k = MK(m, 0); minput!(m, :rx, 4); minput!(m, :me, 3); S(n, w; init = 0) = mstate!(m, n, w; init = init); par(x, y, mx, my) = k(:lin2, x, y, c(mx, 32), c(my, 32))
    bits(f) = MCat([fit(k, f(i), 1) for i in 7:-1:0]...)                                             # eight parities as a byte
    eccgen(hi, lo) = named(k, bits(i -> par(lo, hi, ecc_mask(i)...)))
    crcgen(cr, hi, lo) = named(k, MCat([fit(k, (q = CRC_MASK[i+1]; k(:lin3, cr, lo, hi, c(q[1], 16), c(q[2], 32), c(q[3], 32))), 1) for i in 15:-1:0]...))
    inc(s, w) = named(k, fit(k, k(:inc, s), w))
    # ---- receiver: start symbol, 6 words of 18 symbols
    S(:rx0, 4); mnext!(m, :rx0, :rx); S(:r_on, 1); S(:r_n, 5); S(:r_w, 3); S(:r_sh, 72); S(:w_v, 1); S(:w_i, 3)
    beg = k(:both, k(:inv, :r_on), k(:at, :rx0, c(15, 4))); wend = k(:both, :r_on, k(:at, :r_n, c(17, 5))); fend = k(:both, wend, k(:at, :r_w, c(5, 3)))
    mnext!(m, :r_on, k(:set_clr, beg, fend, :r_on)); mnext!(m, :r_n, k(:sel, k(:either, beg, wend), c(0, 5), inc(:r_n, 5))); mnext!(m, :r_w, k(:sel, beg, c(0, 3), k(:sel, wend, inc(:r_w, 3), :r_w)))
    mnext!(m, :r_sh, k(:sel, :r_on, MCat(MSlice(:r_sh, 67, 0), :rx0), :r_sh)); mnext!(m, :w_v, wend); mnext!(m, :w_i, :r_w)
    # ---- one clock later: syndrome, correction
    hi = named(k, MSlice(:r_sh, 71, 40)); lo = named(k, MSlice(:r_sh, 39, 8)); sy = named(k, fit(k, k(:synd, eccgen(hi, lo), MSlice(:r_sh, 7, 0)), 8))
    hit = [k(:at, sy, c(COLS[i+1], 8)) for i in 0:63]; fx(x, o) = named(k, MCat([fit(k, k(:xor2, MSlice(x, i, i), hit[o+i+1]), 1) for i in 31:-1:0]...)); fhi = fx(hi, 32); flo = fx(lo, 0)
    any_(v) = length(v) == 1 ? v[1] : k(:either, any_(v[1:end÷2]), any_(v[end÷2+1:end])); hitc = any_([[k(:at, sy, c(1 << i, 8)) for i in 0:7]; hit]); clean = k(:is0, sy)
    S(:d_v, 1); S(:d_i, 3); S(:d_hi, 32); S(:d_lo, 32); S(:d_fix, 1); S(:d_bad, 1); mnext!(m, :d_v, :w_v); mnext!(m, :d_i, :w_i); mnext!(m, :d_hi, fhi); mnext!(m, :d_lo, flo); mnext!(m, :d_fix, hitc); mnext!(m, :d_bad, k(:both, k(:inv, clean), k(:inv, hitc)))
    # ---- store, CRC, header
    d64 = MCat(:d_hi, :d_lo); dv(i) = k(:both, :d_v, k(:at, :d_i, c(i, 3))); first_ = dv(0); last_ = dv(5); S(:hdr, 64); mnext!(m, :hdr, k(:sel, first_, d64, :hdr)); for r in 0:3; S(Symbol(:in, r), 64); mnext!(m, Symbol(:in, r), k(:sel, dv(r + 1), d64, Symbol(:in, r))); end
    S(:r_crc, 16); S(:r_bad, 1); S(:r_fix, 3); mnext!(m, :r_crc, k(:sel, :d_v, crcgen(named(k, k(:sel, first_, c(0xffff, 16), :r_crc)), :d_hi, :d_lo), :r_crc))
    mnext!(m, :r_bad, k(:sel, :d_v, k(:either, k(:both, k(:inv, first_), :r_bad), :d_bad), :r_bad)); mnext!(m, :r_fix, k(:sel, :d_v, named(k, fit(k, k(:add, named(k, k(:sel, first_, c(0, 3), :r_fix)), :d_fix), 3)), :r_fix))
    crcok = k(:both, k(:at, :r_crc, MSlice(:d_lo, 15, 0)), k(:inv, k(:either, :r_bad, :d_bad))); mine = k(:at, MSlice(:hdr, 63, 61), :me)
    S(:st, 3); idle = k(:at, :st, c(0, 3)); go = k(:and3, last_, k(:both, crcok, mine), idle); drop = k(:both, last_, k(:inv, go)); S(:err_q, 1); mnext!(m, :err_q, k(:either, :err_q, drop)); moutput!(m, :err, 1, :err_q)
    S(:fixes, 16); mnext!(m, :fixes, k(:sel, go, named(k, fit(k, k(:sat_add, named(k, fit(k, k(:add, :r_fix, :d_fix), 3)), MSlice(:d_lo, 31, 16)), 16)), :fixes))
    # ---- sequencer: 0 idle, 1 array, 2 read out, 3 softmax, 4 hand over to the transmitter
    op = MSlice(:hdr, 49, 46); isop(i) = k(:both, go, k(:at, op, c(i, 4))); S(:n, 5); S(:row, 2); is(s) = k(:at, :st, c(s, 3)); t_run = k(:and3, is(1), k(:at, :n, c(11 + lat, 5)), ONE); ro_end = k(:both, is(2), k(:at, :row, c(3, 2)))
    sx_row = k(:both, is(3), k(:at, :n, c(21, 5))); sx_end = k(:both, sx_row, k(:at, :row, c(3, 2))); S(:t_on, 1); hand = k(:both, is(4), k(:inv, :t_on))
    nst = k(:sel, go, named(k, k(:sel, k(:at, op, c(1, 4)), c(1, 3), k(:sel, k(:at, op, c(2, 4)), c(3, 3), c(4, 3)))), k(:sel, t_run, c(2, 3), k(:sel, k(:either, ro_end, sx_end), c(4, 3), k(:sel, hand, c(0, 3), :st))))
    mnext!(m, :st, nst); mnext!(m, :n, k(:sel, k(:either, go, k(:either, t_run, sx_row)), c(0, 5), inc(:n, 5))); mnext!(m, :row, k(:sel, go, c(0, 2), k(:sel, k(:either, is(2), sx_row), inc(:row, 2), :row)))
    S(:hq, 64); mnext!(m, :hq, k(:sel, go, :hdr, :hq))
    el(q, j) = MSlice(q, 63 - 16j, 48 - 16j)                                                         # element j (from 0) of a row
    for r in 0:3; S(Symbol(:B, r), 64); mnext!(m, Symbol(:B, r), k(:sel, isop(0), Symbol(:in, r), Symbol(:B, r))); S(Symbol(:x, r), 64); end
    # ---- edges of the array: row i of A and column j of B, delayed by i and j clocks
    pick(q4, base) = (v = c(0, 16); for t in 0:3; v = k(:sel, k(:both, is(1), k(:at, :n, c(base + t, 5))), q4[t+1], v); end; v)
    for i in 0:3; moutput!(m, Symbol(:west, i), 16, pick([el(Symbol(:x, i), t) for t in 0:3], i)); moutput!(m, Symbol(:north, i), 16, pick([el(Symbol(:B, t), i) for t in 0:3], i)); end
    moutput!(m, :clr, 1, go)
    for r in 0:3, j in 0:3; minput!(m, Symbol(:acc, r, j), 35); end
    rowsel(f) = (v = f(0); for r in 1:3; v = k(:sel, k(:at, :row, c(r, 2)), f(r), v); end; v)
    res = MCat([(a = rowsel(r -> Symbol(:acc, r, j)); named(k, fit(k, k(:bf_pack, k(:at, MSlice(a, 34, 34), ONE), MSlice(a, 33, 24), k(:rnd8, MSlice(a, 23, 0))), 16))) for j in 0:3]...)
    # ---- softmax of row `row`: n = 0 fixed point, 1 maximum and 2^-d, 2 .. 3 sum, 4 .. 20 quotient bits, 21 BF16
    xr = rowsel(r -> Symbol(:x, r)); at_(i) = k(:both, is(3), k(:at, :n, c(i, 5))); P = Symbol[]; F = [mstate!(m, Symbol(:F, j), 17; signed = true) for j in 0:3]
    for j in 0:3; v = named(k, el(xr, j)); mnext!(m, F[j+1], k(:fix_s, k(:bf_s, v), k(:fix_u, k(:bf_e, v), k(:bf_m, v)))); end
    S(:mx, 17); mx = k(:max2, k(:max2, F[1], F[2]), k(:max2, F[3], F[4])); pr = [mstate!(m, Symbol(:P, j), 19) for j in 0:3]; S(:D, 19); qs = [S(Symbol(:Q, j), 17) for j in 0:3]; T_ = [S(Symbol(:T, j), 18) for j in 0:3]
    mnext!(m, :mx, c(0, 17))
    for j in 0:3; mnext!(m, T_[j+1], named(k, fit(k, k(:log2e, k(:sub, mx, F[j+1])), 18))); t = T_[j+1]; ex = named(k, fit(k, k(:expq, k(:exp_a, k(:hi5, t)), k(:exp_b, k(:lo5, t)), t), 17))
        q = Symbol(:P, j); mnext!(m, q, k(:sel, at_(2), MCat(c(0, 2), ex), k(:sel, k(:lt, c(3, 5), :n), named(k, fit(k, k(:div_r, q, :D), 19)), q))); mnext!(m, Symbol(:Q, j), MCat(MSlice(Symbol(:Q, j), 15, 0), k(:div_b, q, :D))); end
    mnext!(m, :D, k(:sel, at_(3), named(k, fit(k, k(:add, k(:add, :P0, :P1), k(:add, :P2, :P3)), 19)), :D))
    n17(f, v) = named(k, fit(k, k(f, v), 17)); sm = MCat([(q = Symbol(:Q, j); a = n17(:q_n8, q); b = n17(:q_n4, a); e = n17(:q_n2, b); g = n17(:q_n1, e); named(k, fit(k, k(:q_bf, k(:q_rnd, g), k(:q_z, q, a, b, e), q), 16))) for j in 0:3]...)
    for r in 0:3; x = Symbol(:x, r); here = k(:at, :row, c(r, 2)); mnext!(m, x, k(:sel, go, Symbol(:in, r), k(:sel, k(:both, is(2), here), res, k(:sel, k(:both, sx_row, here), sm, x)))); end
    # ---- transmitter: header of the next hop, four rows, trailer with the count of corrected words and the CRC
    for r in 0:3; S(Symbol(:o, r), 64); mnext!(m, Symbol(:o, r), k(:sel, hand, Symbol(:x, r), Symbol(:o, r))); end
    S(:t_h, 64); mnext!(m, :t_h, k(:sel, hand, MCat(MSlice(:hq, 45, 43), :me, MSlice(:hq, 57, 50), MSlice(:hq, 42, 39), MSlice(:hq, 38, 0), c(0, 7)), :t_h)); S(:t_f, 16); mnext!(m, :t_f, k(:sel, hand, :fixes, :t_f))
    S(:t_n, 5); S(:t_w, 3); S(:t_sh, 72); S(:t_crc, 16); S(:t_st, 1); S(:tx_q, 4); load = k(:both, :t_on, k(:either, :t_st, k(:at, :t_n, c(17, 5)))); fin = k(:both, load, k(:at, :t_w, c(6, 3)))
    w = :t_h; for r in 0:3; w = k(:sel, k(:at, :t_w, c(r + 1, 3)), Symbol(:o, r), w); end; w = k(:sel, k(:at, :t_w, c(5, 3)), MCat(c(0, 32), :t_f, :t_crc), w); whi = named(k, MSlice(w, 63, 32)); wlo = named(k, MSlice(w, 31, 0))
    mnext!(m, :t_on, k(:set_clr, hand, fin, :t_on)); mnext!(m, :t_st, hand); mnext!(m, :t_n, k(:sel, k(:either, hand, load), c(0, 5), inc(:t_n, 5))); mnext!(m, :t_w, k(:sel, hand, c(0, 3), k(:sel, load, inc(:t_w, 3), :t_w)))
    mnext!(m, :t_sh, k(:sel, load, MCat(w, eccgen(whi, wlo)), MCat(MSlice(:t_sh, 67, 0), c(0, 4)))); mnext!(m, :t_crc, k(:sel, hand, c(0xffff, 16), k(:sel, load, crcgen(:t_crc, whi, wlo), :t_crc)))
    mnext!(m, :tx_q, k(:sel, :t_st, c(15, 4), k(:sel, k(:both, :t_on, k(:inv, :t_st)), MSlice(:t_sh, 71, 68), c(0, 4)))); moutput!(m, :tx, 4, :tx_q); moutput!(m, :busy, 1, k(:inv, idle)); m
end
"Wiring of the tile. The multipliers are instances of `mulname`."
function top(name, mulname)
    io = IOBuffer(); println(io, "// GENERATED by epic_ocs/tpu/tpu_rtl.jl. rx, tx: one bit per wavelength (four CWDM lines), light on = 1.\nmodule $name(input wire clk, input wire rst_n, input wire [2:0] me, input wire [3:0] rx, output wire [3:0] tx, output wire err, output wire busy);\n  wire clr;")
    for i in 0:3, j in 0:4; println(io, "  wire [15:0] a_$(i)_$j, b_$(j)_$i;"); end; for i in 0:3, j in 0:3; println(io, "  wire [34:0] acc_$i$j; wire [7:0] ma_$i$j, mb_$i$j; wire [15:0] mp_$i$j;"); end
    println(io, "  tpu_ctl u_ctl(.clk(clk), .rst_n(rst_n), .rx(rx), .me(me), .tx(tx), .err(err), .busy(busy), .clr(clr), ", join([".west$i(a_$(i)_0), .north$i(b_0_$i)" for i in 0:3], ", "), ", ", join([".acc$r$j(acc_$r$j)" for r in 0:3 for j in 0:3], ", "), ");")
    for i in 0:3, j in 0:3
        println(io, "  $mulname u_mul_$i$j(.clk(clk), .rst_n(rst_n), .a(ma_$i$j), .b(mb_$i$j), .mp(mp_$i$j));")
        println(io, "  tpu_pe u_pe_$i$j(.clk(clk), .rst_n(rst_n), .clr(clr), .a(a_$(i)_$j), .b(b_$(i)_$j), .a_out(a_$(i)_$(j+1)), .b_out(b_$(i+1)_$j), .ma(ma_$i$j), .mb(mb_$i$j), .mp(mp_$i$j), .acc(acc_$i$j));")
    end; println(io, "endmodule"); String(take!(io))
end
function make_tpu(dir, kind)
    lat = kind == :optical ? 4 : 1; name = kind == :optical ? "tpu_tile_optical" : "tpu_tile"; ms = kind == :optical ? [pe(lat), ctl(lat)] : [mul8(), pe(lat), ctl(lat)]
    v = Vector{String}(undef, length(ms)); for i in eachindex(ms); b = build_machine(ms[i], mkpath(joinpath(dir, "$(kind)_$(ms[i].name)")); reset = "rst_n"); b.ok || error(first(b.log, 3000)); v[i] = read(b.verilog_path, String); end
    f = joinpath(dir, name * ".v"); write(f, top(name, kind == :optical ? "optical_mul8" : "tpu_mul8") * "\n" * join(v, "\n")); (file = f, register_bits = sum(sum(s[2].w for s in m.states) * (m.name == "tpu_ctl" ? 1 : 16) for m in ms))
end
if abspath(PROGRAM_FILE) == @__FILE__; for k in (length(ARGS) > 1 ? (Symbol(ARGS[2]),) : (:electronic, :optical)); println(k, " ", make_tpu(mkpath(abspath(ARGS[1])), k)); end; end
