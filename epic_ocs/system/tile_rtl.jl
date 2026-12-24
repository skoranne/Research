# Compute tiles of the EPIC chip: KAPORIN or GDN_HLS behind one optical port of the projective-plane switch.
#
# A tile has five signals: clk, rst_n, rx (from the photodiode receiver), tx (to the 10 V stage of the modulator), err.
# The block is the one of bsc_julia (examples/kaporin/hls, examples/redwood_gdn), unchanged. Its memories, which its own
# project keeps outside the chip, are register files here and are loaded through the light, so a tile needs no other data pin.
#
# Link (both directions the same, dark = 0, light = 1, one bit = 4 clocks, the receiver samples the third clock):
#     1 | kind[2] | tag[4] | data[32] | crc[8] | 0 0      most significant bit first, CRC-8 (x^8 + x^2 + x + 1, start 0xFF)
#   kind 0  token / x (to a tile), answer word (from a tile)      kind 1  set the load address: data = memory[4] : word[16]
#   kind 2  write data at the load address, address + 1           kind 3  echo: comes back unchanged (link test)
# A frame with a wrong CRC is dropped and sets err (until reset). There is no backward channel through the switch, so the
# sender waits for the answer and repeats after a time-out. GDN_HLS has a state: a token with the tag of the last answered token
# is not computed again, its answer is repeated. KAPORIN has none and simply computes again. Tiles copy the tag into the answer.
using JuliaXLS, JuliaXLS.MealyXLS
using Printf, Random
const NOC = joinpath(dirname(pathof(JuliaXLS)), "..", "examples", "ocs_noc")
const TILE_KERNELS = read(joinpath(@__DIR__, "tile_kernels.jl"), String)
const PAY = 38                                    # kind, tag, data
const FRAME = 1 + PAY + 8                         # start, payload, crc

"CRC step and frame in Julia (reference for the RTL)."
crc8(c::Int, b::Int) = (f = ((c >> 7) & 1) ⊻ b; ((c << 1) & 0xff) ⊻ (f == 1 ? 7 : 0))
function frame_bits(kind::Integer, tag::Integer, data::Integer)
    w = (big(kind) << 36) | (big(tag) << 32) | (big(data) & 0xffffffff); b = [Int((w >> i) & 1) for i in PAY-1:-1:0]
    c = foldl(crc8, b; init = 0xff)
    [1; b; [(c >> i) & 1 for i in 7:-1:0]; 0; 0]
end

"Controller of a tile: link, memories, configuration, endpoint. `blk` is :kaporin or :gdn, `mems` the memories (name, bits, words)."
function build_tile_ctl(blk::Symbol, mems; name::String)
    m = Machine(name, TILE_KERNELS); uid = Ref(0)
    w!(fn, a...) = mlet!(m, Symbol(:w, uid[] += 1), fn, a...)
    one = MConst(1, 1); nul = MConst(0, 1); c(v, w) = MConst(v, w)
    nm!(n, x) = mlet!(m, n, :latch, one, x, x)
    fit(sig, w) = (sw = signal_type(m, sig).w; sw >= w ? MSlice(sig, w - 1, 0) : MCat(MConst(0, w - sw), sig))
    inc!(sig, w) = fit(w!(:inc, sig), w)
    minput!(m, :rx, 1)
    # ---------------------------------------------------------------- receiver
    mstate!(m, :rx0, 1); mstate!(m, :rx1, 1); mnext!(m, :rx0, :rx); mnext!(m, :rx1, :rx0)
    mstate!(m, :r_on, 1); mstate!(m, :r_arm, 1); mstate!(m, :r_ph, 2); mstate!(m, :r_n, 6); mstate!(m, :r_sh, PAY); mstate!(m, :r_crc, 8); mstate!(m, :r_end, 1)
    begin_ = mlet!(m, :r_begin, :and3, w!(:inv, :r_on), :r_arm, :rx1)
    smp = mlet!(m, :r_smp, :both, :r_on, w!(:at, :r_ph, c(2, 2)))
    first_ = w!(:both, smp, w!(:at, :r_n, c(0, 6))); false_start = w!(:both, first_, w!(:inv, :rx1))
    last_ = mlet!(m, :r_last, :both, smp, w!(:at, :r_n, c(FRAME - 1, 6)))
    mnext!(m, :r_on, w!(:set_clr, begin_, w!(:either, last_, false_start), :r_on))
    mnext!(m, :r_arm, w!(:set_clr, w!(:both, w!(:inv, :r_on), w!(:inv, :rx1)), begin_, :r_arm))
    mnext!(m, :r_ph, w!(:mux_sel, begin_, c(1, 2), inc!(:r_ph, 2)))
    mnext!(m, :r_n, w!(:mux_sel, begin_, c(0, 6), w!(:latch, smp, inc!(:r_n, 6), :r_n)))
    data_bit = w!(:and3, smp, w!(:ne, :r_n, c(0, 6)), one); in_pay = w!(:both, data_bit, w!(:lt, :r_n, c(PAY + 1, 6)))
    mnext!(m, :r_sh, w!(:latch, in_pay, MCat(MSlice(:r_sh, PAY - 2, 0), :rx1), :r_sh))
    function crcstep(reg, bit)
        fb = w!(:xor2, nm!(Symbol(:cb, uid[] += 1), MSlice(reg, 7, 7)), bit)
        MCat(MSlice(reg, 6, 2), w!(:xor2, nm!(Symbol(:cb, uid[] += 1), MSlice(reg, 1, 1)), fb), w!(:xor2, nm!(Symbol(:cb, uid[] += 1), MSlice(reg, 0, 0)), fb), fb)
    end
    mnext!(m, :r_crc, w!(:mux_sel, begin_, c(0xff, 8), w!(:latch, data_bit, crcstep(:r_crc, :rx1), :r_crc)))
    mnext!(m, :r_end, last_)
    good = mlet!(m, :got, :both, :r_end, w!(:at, :r_crc, c(0, 8)))
    mstate!(m, :err_q, 1); mnext!(m, :err_q, w!(:set_clr, w!(:both, :r_end, w!(:inv, good)), nul, :err_q))
    nm!(:k, MSlice(:r_sh, 37, 36)); nm!(:tag, MSlice(:r_sh, 35, 32)); nm!(:d, MSlice(:r_sh, 31, 0))
    is(k) = w!(:both, good, w!(:at, :k, c(k, 2)))
    # ---------------------------------------------------------------- load address and memories
    AW = maximum(ndigits(max(x.words - 1, 1), base = 2) for x in mems)
    mstate!(m, :l_mem, 4); mstate!(m, :l_a, AW); set_a = is(1); wr = mlet!(m, :l_wr, :both, good, w!(:at, :k, c(2, 2)))
    mnext!(m, :l_mem, w!(:latch, set_a, MSlice(:d, 19, 16), :l_mem))
    mnext!(m, :l_a, w!(:mux_sel, set_a, MSlice(:d, AW - 1, 0), w!(:latch, wr, inc!(:l_a, AW), :l_a)))
    for (i, x) in enumerate(mems)
        aw = max(1, ndigits(x.words - 1, base = 2)); a = Symbol(x.name, :_addr); q = Symbol(x.name, :_q)
        minput!(m, a, aw); mregfile!(m, Symbol(:m_, x.name), x.bits, x.words)
        mwrite!(m, Symbol(:m_, x.name), w!(:both, wr, w!(:at, :l_mem, c(i - 1, 4))), MSlice(:l_a, aw - 1, 0), MSlice(:d, x.bits - 1, 0))
        if x.rw
            minput!(m, Symbol(x.name, :_we), 1); minput!(m, Symbol(x.name, :_wdata), x.bits)
            mwrite!(m, Symbol(:m_, x.name), Symbol(x.name, :_we), a, Symbol(x.name, :_wdata))
        end
        mstate!(m, q, x.bits); mnext!(m, q, w!(:rd, Symbol(:m_, x.name), a)); moutput!(m, Symbol(x.name, :_rdata), x.bits, q)
    end
    # ---------------------------------------------------------------- endpoint
    minput!(m, :b_ready, 1); minput!(m, :b_done, 1)
    mstate!(m, :st, 2); mstate!(m, :tag_q, 4); mstate!(m, :in_q, 32); mstate!(m, :echo, 1); mstate!(m, :t_on, 1)
    idle = w!(:at, :st, c(0, 2)); word0 = w!(:both, idle, is(0)); ping = w!(:both, idle, is(3))
    go = mlet!(m, :go, :both, w!(:at, :st, c(1, 2)), :b_ready); fin = mlet!(m, :fin, :both, w!(:at, :st, c(2, 2)), :b_done)
    beat = mlet!(m, :beat, :both, w!(:at, :st, c(3, 2)), w!(:inv, :t_on))
    if blk == :gdn
        mstate!(m, :have, 1); mstate!(m, :have_tag, 4); mstate!(m, :res, 8); minput!(m, :b_result, 8)
        seen = w!(:both, :have, w!(:at, :tag, :have_tag)); accept = w!(:both, word0, w!(:inv, seen)); again = w!(:either, ping, w!(:both, word0, seen))
        mnext!(m, :have, w!(:set_clr, fin, nul, :have)); mnext!(m, :have_tag, w!(:latch, fin, :tag_q, :have_tag)); mnext!(m, :res, w!(:latch, fin, :b_result, :res))
        sent = beat; ans = MCat(c(0, 24), :res)
        moutput!(m, :b_tok, 8, MSlice(:in_q, 7, 0))
    else
        accept = word0; again = ping; mstate!(m, :cnt, 3); fc = w!(:both, idle, good); regs = Symbol[]
        for i in 1:6; minput!(m, Symbol(:b_result_, i), 32); push!(regs, mstate!(m, Symbol(:r, i), 32)); mnext!(m, Symbol(:r, i), w!(:latch, fin, Symbol(:b_result_, i), Symbol(:r, i))); end
        mnext!(m, :cnt, w!(:mux_sel, fc, c(0, 3), w!(:latch, beat, inc!(:cnt, 3), :cnt)))
        sent = w!(:both, beat, w!(:either, :echo, w!(:at, :cnt, c(5, 3)))); ans = :r1
        for i in 2:6; ans = w!(:mux_sel, w!(:at, :cnt, c(i - 1, 3)), Symbol(:r, i), ans); end
        moutput!(m, :b_x, 32, :in_q)
        for (i, (nm, wd)) in enumerate((("n", 16), ("steps", 16), ("ns", 16), ("eps", 32)))         # memory 15: the four arguments of KAPORIN
            q = mstate!(m, Symbol(:c_, nm), wd); mnext!(m, q, w!(:latch, w!(:and3, wr, w!(:at, :l_mem, c(15, 4)), w!(:at, nm!(Symbol(:la, i), MSlice(:l_a, 1, 0)), c(i - 1, 2))), MSlice(:d, wd - 1, 0), q))
            moutput!(m, Symbol(:b_, nm), wd, q)
        end
    end
    taken = w!(:either, accept, again)
    mnext!(m, :st, fit(mlet!(m, :st_n, :ep_next, :st, accept, again, go, fin, sent), 2))
    mnext!(m, :tag_q, w!(:latch, taken, :tag, :tag_q)); mnext!(m, :in_q, w!(:latch, taken, :d, :in_q)); mnext!(m, :echo, w!(:latch, taken, ping, :echo))
    moutput!(m, :b_start, 1, go)
    # ---------------------------------------------------------------- transmitter
    mstate!(m, :t_ph, 2); mstate!(m, :t_n, 6); mstate!(m, :t_sh, PAY + 1); mstate!(m, :t_crc, 8); mstate!(m, :t_line, 1)
    tick = w!(:both, :t_on, w!(:at, :t_ph, c(3, 2))); t_end = w!(:both, tick, w!(:at, :t_n, c(FRAME + 1, 6)))
    out_d = w!(:mux_sel, :echo, :in_q, ans); out_k = w!(:mux_sel, :echo, c(3, 2), c(0, 2))
    mnext!(m, :t_on, w!(:set_clr, beat, t_end, :t_on)); mnext!(m, :t_ph, w!(:mux_sel, beat, c(0, 2), inc!(:t_ph, 2)))
    mnext!(m, :t_n, w!(:mux_sel, beat, c(0, 6), w!(:latch, tick, inc!(:t_n, 6), :t_n)))
    mnext!(m, :t_sh, w!(:mux_sel, beat, MCat(one, out_k, :tag_q, out_d), w!(:latch, tick, MCat(MSlice(:t_sh, PAY - 1, 0), nul), :t_sh)))
    nm!(:t_top, MSlice(:t_sh, PAY, PAY)); nm!(:t_c7, MSlice(:t_crc, 7, 7)); in_crc = w!(:inv, w!(:lt, :t_n, c(PAY + 1, 6)))
    crc_n = w!(:mux_sel, in_crc, MCat(MSlice(:t_crc, 6, 0), nul), crcstep(:t_crc, :t_top))
    mnext!(m, :t_crc, w!(:mux_sel, beat, c(0xff, 8), w!(:latch, w!(:both, tick, w!(:ne, :t_n, c(0, 6))), crc_n, :t_crc)))
    mnext!(m, :t_line, w!(:both, :t_on, w!(:mux_sel, in_crc, :t_c7, :t_top)))                         # after the 8 crc bits zeros follow: the gap
    moutput!(m, :tx, 1, :t_line); moutput!(m, :err, 1, :err_q)
    m
end

const KAP_MEMS = [(name = n, bits = 32, words = w, rw = false) for (n, w) in (:a => 16, :b => 16, :q => 64, :w => 64, :qp => 64, :vgv => 16, :slq => 16, :vn2 => 16, :ua => 16, :ub => 16)]
const GDN_MEMS = [(name = :w, bits = 16, words = 1000, rw = false), (name = :s, bits = 16, words = 64, rw = true), (name = :logits, bits = 16, words = 8, rw = true)]

"The top of a tile: controller and block, wiring only."
function tile_top(top, ctl, blkmod, blk, mems)
    rng(w) = w == 1 ? "" : "[$(w - 1):0] "; io = IOBuffer(); cc = String[]; bc = String[]; decl = String[]
    net(w, n) = (push!(decl, "  wire $(rng(w))$n;"); n)
    for x in mems
        aw = max(1, ndigits(x.words - 1, base = 2))
        for (s, w) in ((:_addr, aw), (:_rdata, x.bits)); n = net(w, "$(x.name)$s"); push!(cc, ".$n($n)"); push!(bc, ".$n($n)"); end
        x.rw && for (s, w) in ((:_we, 1), (:_wdata, x.bits)); n = net(w, "$(x.name)$s"); push!(cc, ".$n($n)"); push!(bc, ".$n($n)"); end
    end
    for (c, b, w) in (("b_ready", "ready", 1), ("b_done", "done", 1), ("b_start", "start", 1)); net(w, c); push!(cc, ".$c($c)"); push!(bc, ".$b($c)"); end
    more = blk == :gdn ? [("b_result", "result", 8), ("b_tok", "tok", 8)] : [[("b_result_$i", "result_$i", 32) for i in 1:6]; ("b_x", "x", 32); [("b_$n", n, w) for (n, w) in (("n", 16), ("steps", 16), ("ns", 16), ("eps", 32))]]
    for (c, b, w) in more; net(w, c); push!(cc, ".$c($c)"); push!(bc, ".$b($c)"); end
    println(io, "// GENERATED by epic_ocs/system/tile_rtl.jl: ", blkmod, " behind one optical port. clk rst_n rx tx err.")
    println(io, "module $top(input wire clk, input wire rst_n, input wire rx, output wire tx, output wire err);\n", join(decl, "\n"))
    println(io, "  $ctl u_ctl(.clk(clk), .rst_n(rst_n), .rx(rx), .tx(tx), .err(err), ", join(cc, ", "), ");")
    println(io, "  $blkmod u_blk(.clk(clk), .rst_n(rst_n), ", join(bc, ", "), ");\nendmodule")
    String(take!(io))
end

"Generate one tile into dir/<top>.v. The Verilog of the block is taken from `blkfile`, generated by the block's own project."
function make_tile(blk::Symbol, dir, blkfile)
    top = "epic_tile_$blk"; ctl = "tile_ctl_$blk"; mems = blk == :gdn ? GDN_MEMS : KAP_MEMS; blkmod = splitext(basename(blkfile))[1]
    m = build_tile_ctl(blk, mems; name = ctl); b = build_machine(m, mkpath(joinpath(dir, "ctl_$blk")); reset = "rst_n"); b.ok || error(b.log)
    v = joinpath(dir, top * ".v"); write(v, tile_top(top, ctl, blkmod, blk, mems) * "\n" * read(b.verilog_path, String) * "\n" * read(blkfile, String))
    (top = top, verilog = v, memory_bits = sum(x.bits * x.words for x in mems), register_bits = sum(s[2].w for s in m.states))
end
