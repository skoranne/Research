# Check of one tile in Icarus Verilog:  julia --project=$HOME/GITHUB/bsc_julia tile_check.jl kaporin|gdn RTLDIR [mutant]
# The host loads every memory through the link, asks for tokens, sends a wrong frame, repeats a tag and sends an echo; every answer
# is compared with kaporin_core / gdn_token run by Julia. Cases: light pulses 90 ns longer and 40 ns shorter
# than the bit (the window of the receiver, bit = 200 ns), and four clock phases between host and tile.
using Random, Printf
include(joinpath(@__DIR__, "simrun.jl"))
const HERE = @__DIR__; const NOC = joinpath(homedir(), "GITHUB", "bsc_julia", "examples")
module K; include(joinpath(homedir(), "GITHUB", "bsc_julia", "examples", "kaporin", "hls", "kaporin_hls.jl")); end
module G; include(joinpath(homedir(), "GITHUB", "bsc_julia", "examples", "redwood_gdn", "gdn_hls.jl")); end
const KM = (:a => 16, :b => 16, :q => 64, :w => 64, :qp => 64, :vgv => 16, :slq => 16, :vn2 => 16, :ua => 16, :ub => 16)
step_(op, k = 0, t = 0, d = 0; hi = 0) = (big(op) << 68) | (big(hi) << 40) | (big(k) << 36) | (big(t) << 32) | big(d & 0xffffffff)
u32(x) = Int(reinterpret(UInt32, Int32(x)))
"Steps that load a tile, and a function token -> expected answers."
function kap_tile(rng)
    mem = Dict(n => rand(rng, Int32, l) for (n, l) in KM); cfg = (UInt16(16), UInt16(3), UInt16(16), Int32(77)); P = BigInt[]
    for (i, (n, l)) in enumerate(KM); push!(P, step_(1, 1, 0, (i - 1) << 16)); append!(P, step_(1, 2, 0, u32(v)) for v in mem[n]); end
    push!(P, step_(1, 1, 0, 15 << 16)); append!(P, step_(1, 2, 0, Int(v)) for v in cfg)
    P, x -> [u32(v) for v in K.kaporin_core((mem[n] for (n, _) in KM)..., cfg..., reinterpret(Int32, UInt32(x)))]
end
function gdn_tile(seed)
    w = Int16.(G.gdn_weights(G.GDN_CFG; seed = seed)); s = zeros(Int16, G.GDN_NS); lg = zeros(Int16, G.V)
    P = [step_(1, 1, 0, 0); [step_(1, 2, 0, Int(reinterpret(UInt16, v))) for v in w]]
    P, tok -> [Int(G.gdn_token(UInt8(tok), w, s, lg))]
end
function runtile(blk, rtl, dir; rise, fall, phase, seed = 5)
    mkpath(dir); rng = MersenneTwister(seed); P, f = blk == "gdn" ? gdn_tile(seed) : kap_tile(rng); want = Dict{Int,Any}()
    n = blk == "gdn" ? 1 : 6
    ask(t, d, ans) = (push!(P, step_(7, 0, t, d; hi = (n << 4) | 1)); want[length(P)-1] = [(0, t, a) for a in ans])
    echo(t, d) = (push!(P, step_(7, 3, t, d; hi = (1 << 4) | 1)); want[length(P)-1] = [(3, t, d)])
    echo(9, 0xdeadbeef); last_ = Any[]
    for (t, tok) in enumerate(blk == "gdn" ? [3, 1, 4, 5] : [3, 0xfffffff0, 123456789]); last_ = f(tok); ask(t, tok, last_); t == 2 && blk == "gdn" && ask(t, tok, last_); end
    ber = [0, 7, 8, 20, 39, 40, 44]                                                     # wrong frames (one bit each): crc, data, tag, kind
    for b in ber; push!(P, step_(5, 0, 6, 2; hi = b)); end
    push!(P, step_(5, 2, 0, 0x1234; hi = 9)); push!(P, step_(4, 0, 0, 3000)); echo(5, 1)
    tok = 7; ask(7, tok, f(tok))
    open(io -> foreach(x -> println(io, string(x, base = 16, pad = 18)), P), joinpath(dir, "host.hex"), "w")
    write(joinpath(dir, "tb.v"), """
`timescale 1ns/1ps
module tb; reg clk = 0, clkh = 0, rst_n = 0; wire htx, hrx, rx, tx, err; wire [13:0] dead;
  always #25 clk = ~clk; always @(clk) clkh <= #($phase) clk;
  link_host #(.PROG("host.hex"), .NP($(length(P)))) host(.clk(clkh), .tx(htx), .rx(hrx), .sen(), .sdi(), .sdo(1'b0), .busy(1'b0), .dead(dead), .done());
  light_path #($rise, $fall) p1(htx, rx); light_path #($rise, $fall) p2(tx, hrx);
  epic_tile_$blk dut(.clk(clk), .rst_n(rst_n), .rx(rx), .tx(tx), .err(err));
  reg e0 = 0; always @(posedge err) \$display("ERR %0t", \$time); initial #120 rst_n = 1; initial #400_000_000 begin \$display("TB_TIMEOUT"); \$finish; end
endmodule
""")
    t = @elapsed out = simrun(dir, [joinpath(dir, "tb.v"), joinpath(HERE, "link_host.v"), rtl], ["host.hex"])
    got = Dict{Int,Any}()
    for l in eachline(IOBuffer(out)); x = split(l); !isempty(x) && x[1] == "R" && push!(get!(got, parse(Int, x[2]), Any[]), (parse(Int, x[3]), parse(Int, x[4]), parse(Int, x[5], base = 16))); end
    bad = count(k -> get(got, k, nothing) != want[k], keys(want)); err = occursin("ERR", out); st = match(r"STAT.*", out)
    (ok = bad == 0 && err && occursin("HOST_DONE", out), bad = bad, asked = length(want), steps = length(P), err_seen = err, stat = st === nothing ? last(out, 200) : st.match, wall = round(t, digits = 1))
end
if abspath(PROGRAM_FILE) == @__FILE__
    blk, dir = ARGS[1], ARGS[2]; rtl = length(ARGS) > 2 ? ARGS[3] : joinpath(dir, "epic_tile_$blk.v"); cases = [(20, 110, 0), (60, 20, 17), (39, 31, 33), (5, 5, 49)]
    ok = true; res = Vector{Any}(undef, length(cases))
    @sync for (i, (r, f, p)) in enumerate(cases); Threads.@spawn res[i] = runtile(blk, rtl, joinpath(dir, "check_$(blk)_$i"); rise = r, fall = f, phase = p); end
    for (c, r) in zip(cases, res); println("$blk rise/fall/clock phase ns $c: ", r.ok ? "PASS" : "FAIL", " ", r); global ok &= r.ok; end
    exit(ok ? 0 : 1)
end
