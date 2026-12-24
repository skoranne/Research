# The whole EPIC chip in one simulation: two KAPORIN tiles, two GDN_HLS tiles, the driver core and the host, joined by the light paths of the
# drawn photonic chip (out/epic_light.json, taken from the waveguides of the layout).
#   julia -t 4 --project=$HOME/GITHUB/bsc_julia system_check.jl [RTLDIR]
# The host sets the circuits through the driver core, loads all four tiles through the switch, runs the pipeline host -> GDN -> KAPORIN -> host in all
# four pairings, then loses a hub in the middle, sees the time-out, reports the failure and repeats the request. Every answer is compared with the
# Julia blocks. Controls, which must fail: the failure is not reported; two bits of the driver bus are swapped; one tile holds the weights of the other.
include(joinpath(@__DIR__, "tile_check.jl")); import JSON
const LIGHT = JSON.parsefile(joinpath(HERE, "..", "out", "epic_light.json"))
module D; include(joinpath(@__DIR__, "..", "eic", "ocs_driver_core.jl")); end
const CFG = D.load_driver_cfg()
"Light of the drawn chip as logic: a cell passes its input to the upper branch when its bit is 1; a dead hub is dark."
function light_verilog(; swap = nothing)
    c = LIGHT["cells"]; nn = 1 + maximum(maximum((x["root"], x["up"], x["dn"])) for x in c); src = Dict{Int,String}(); bit(i) = i < 238 ? "drv[$(swap === nothing ? i : i == swap[1] ? swap[2] : i == swap[2] ? swap[1] : i)]" : "mod[$(i - 238)]"
    set(n, e) = (haskey(src, n) && error("two sources for waveguide $n"); src[n] = e)
    for (a, l) in enumerate(LIGHT["laser"]); set(l, "1'b1"); end
    hub = Dict(D.off_dm(CFG, p, h, r) => 7p + h for p in 0:1 for h in 0:6 for r in 0:2)
    for x in c
        i = x["bit"]; r, u, d = x["root"], x["up"], x["dn"]
        if x["split"]; g = haskey(hub, i) ? " & ~dead[$(hub[i])]" : ""; set(u, "g[$r] & $(bit(i))$g"); set(d, "g[$r] & ~$(bit(i))$g")
        else; set(r, "$(bit(i)) ? g[$u] : g[$d]"); end
    end
    for x in c, k in (x["split"] ? ("root",) : ("up", "dn")); haskey(src, x[k]) || error("waveguide into cell $(x["bit"]) carries no light"); end
    all(p -> haskey(src, p), LIGHT["switch_out"]) || error("a photodiode without light")
    "module epic_light(input wire [237:0] drv, input wire [6:0] mod, input wire [13:0] dead, output wire [6:0] pd);\n wire [$(nn-1):0] g /*verilator split_var*/;\n" *
        join(" assign g[$n] = $e;\n" for (n, e) in sort(collect(src); by = first)) * join(" assign pd[$i] = g[$p];\n" for (i, p) in enumerate(LIGHT["switch_out"]) for i in (i - 1,)) * "endmodule\n"
end
cmd(op, a, b, x) = (op << 7) | (a << 4) | (b << 1) | x
function runsystem(rtl, dir; report = true, swap = nothing, wrongweights = false, rise = 45, fall = 85, seed = 40)
    mkpath(dir); P = BigInt[]; want = Dict{Int,Any}(); cmds = Int[]; lost = Int[]; rng = MersenneTwister(seed)
    tile = Dict(1 => kap_tile(rng), 2 => kap_tile(rng), 3 => gdn_tile(seed), 4 => gdn_tile(seed + 1)); f = Dict(k => v[2] for (k, v) in tile)
    c!(op, a, b, x = 0) = (push!(P, step_(2, 0, 0, cmd(op, a, b, x))); push!(cmds, length(P) - 1))
    ask(k, t, d, ans; tries = 1) = (push!(P, step_(7, k, t, d; hi = (length(ans) << 4) | tries)); want[length(P)-1] = [(k, t, a) for a in ans])
    for t in 1:4                                                                          # load through the light; the echo closes the loop
        c!(0, 0, t); c!(0, t, 0); append!(P, tile[wrongweights && t == 4 ? 3 : t][1]); ask(3, t, 0xabc00000 + t, [0xabc00000 + t]); c!(1, 0, t); c!(1, 0, 0)
    end
    tag = 0; nx() = (tag = mod(tag, 15) + 1)
    pipe(g, k, tok) = (a = f[g](tok); ask(0, nx(), tok, f[k](a[1])))
    for (g, k) in ((3, 1), (4, 2), (3, 2), (4, 1))
        c!(0, 0, g); c!(0, g, k); c!(0, k, 0)
        for tok in (3, 1, 6); pipe(g, k, tok); end
        if (g, k) == (4, 1)                                                               # the hub that carries GDN -> KAPORIN dies
            h, _, _ = D.drv_route(CFG, g, k, 0); push!(P, step_(6, 0, 0, 1 << h)); a = f[g](5); t = nx(); ans = f[k](a[1])
            push!(P, step_(7, 0, t, 5; hi = (6 << 4) | 1)); push!(lost, length(P) - 1)    # no answer: time-out
            report && c!(2, h, 0, 0); ask(0, t, 5, ans); pipe(g, k, 2)                    # reported, repeated with the same tag, then the next token
        end
        c!(1, 0, g); c!(1, 0, k); c!(1, 0, 0)
    end
    open(io -> foreach(x -> println(io, string(x, base = 16, pad = 18)), P), joinpath(dir, "host.hex"), "w")
    ph = (0, 0, 11, 23, 37)
    write(joinpath(dir, "tb.v"), light_verilog(; swap) * """
`timescale 1ns/1ps
module tb; reg clk = 0, rst_n = 0; wire [237:0] drv, drvd; wire [6:0] mod, pd, rx; wire [13:0] dead; wire sen, sdi, sdo, busy; wire [4:1] err, tck;
  always #25 clk = ~clk; assign mod[6:5] = 0; assign #40 drvd = drv;
  $(join("reg c$i = 0; always @(clk) c$i <= #($(ph[i+1]) + 1) clk; assign tck[$i] = c$i;" for i in 1:4))
  epic_light light(.drv(drvd), .mod(mod), .dead(dead), .pd(pd));
  genvar i; generate for (i = 0; i < 7; i = i + 1) begin : r light_path #($rise, $fall) p(pd[i], rx[i]); end endgenerate
  ocs_driver_core driver(.clk(clk), .rst_n(rst_n), .sen(sen), .sdi(sdi), .sdo(sdo), .busy(busy), .drv(drv));
  link_host #(.PROG("host.hex"), .NP($(length(P)))) host(.clk(clk), .tx(mod[0]), .rx(rx[0]), .sen(sen), .sdi(sdi), .sdo(sdo), .busy(busy), .dead(dead), .done());
  epic_tile_kaporin k0(.clk(tck[1]), .rst_n(rst_n), .rx(rx[1]), .tx(mod[1]), .err(err[1])); epic_tile_kaporin k1(.clk(tck[2]), .rst_n(rst_n), .rx(rx[2]), .tx(mod[2]), .err(err[2]));
  epic_tile_gdn g0(.clk(tck[3]), .rst_n(rst_n), .rx(rx[3]), .tx(mod[3]), .err(err[3])); epic_tile_gdn g1(.clk(tck[4]), .rst_n(rst_n), .rx(rx[4]), .tx(mod[4]), .err(err[4]));
  always @(posedge |err) \$display("ERR %b %0t", err, \$time); initial #120 rst_n = 1; initial #900_000_000 begin \$display("TB_TIMEOUT"); \$finish; end
endmodule
""")
    v = [joinpath(dir, "tb.v"), joinpath(HERE, "link_host.v"), joinpath(rtl, "epic_tile_kaporin.v"), joinpath(rtl, "epic_tile_gdn.v"), joinpath(HERE, "..", "eic", "ocs_driver_core.v")]
    t = @elapsed out = simrun(dir, v, ["host.hex"]); got = Dict{Int,Any}(); acc = Dict{Int,String}(); L = Int[]
    for l in eachline(IOBuffer(out)); x = split(l); isempty(x) && continue
        x[1] == "R" && push!(get!(got, parse(Int, x[2]), Any[]), (parse(Int, x[3]), parse(Int, x[4]), parse(Int, x[5], base = 16)))
        x[1] == "ANSWER" && (acc[parse(Int, x[2])] = x[3]); x[1] == "LOST" && push!(L, parse(Int, x[2])); end
    bad = count(k -> get(got, k, nothing) != want[k], keys(want)); ref = count(k -> !startswith(get(acc, k, "0"), "1"), cmds); st = match(r"STAT.*", out)
    (ok = bad == 0 && ref == 0 && L == lost && !occursin("ERR", out) && occursin("HOST_DONE", out), answers = length(want), wrong = bad, commands = length(cmds), refused = ref, lost = L, lost_expected = lost,
     frame_error = occursin("ERR", out), steps = length(P), stat = st === nothing ? last(out, 300) : st.match, wall = round(t, digits = 1))
end
if abspath(PROGRAM_FILE) == @__FILE__
    rtl = isempty(ARGS) ? joinpath(homedir(), "OSS_DOWNLOADS", "juliaxls_experiments", "epic_chip", "rtl") : ARGS[1]; W = joinpath(rtl, "system")
    runs = [("nominal", (;), true), ("slow edges", (rise = 20, fall = 110, seed = 41), true), ("control: failure not reported", (report = false,), false),
            ("control: driver bits 0 and 3 swapped", (swap = (0, 3),), false), ("control: gdn1 loaded with gdn0's weights", (wrongweights = true,), false)]
    res = Vector{Any}(undef, length(runs)); @sync for (i, r) in enumerate(runs); Threads.@spawn res[i] = runsystem(rtl, joinpath(W, "sys$i"); r[2]...); end
    good = true
    for (r, x) in zip(runs, res); println(r[1], ": ", x.ok ? "PASS" : "FAIL", x.ok == r[3] ? " (as expected) " : " (NOT EXPECTED) ", x); global good &= x.ok == r[3]; end
    exit(good ? 0 : 1)
end
