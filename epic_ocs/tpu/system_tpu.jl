# The TPU chip in one simulation: host, four tiles, driver core and the light of the drawn switch, from ocs_tpu.json.
#   julia system_tpu.jl RTLDIR [electronic|optical] [ocs_tpu.json]
# Every answer is compared with the reference; trace_<kind>.txt follows one packet from BF16 through light and back. Controls must fail.
include("tile_test.jl"); import JSON
const EO = joinpath(@__DIR__, ".."); module D; include(joinpath(@__DIR__, "..", "eic", "ocs_driver_core.jl")); end; const CFG = D.load_driver_cfg()
const LIGHT = JSON.parsefile(joinpath(EO, "out", isfile(joinpath(EO, "out", "tpu4_light.json")) ? "tpu4_light.json" : "epic_light.json"))
"The switch as logic (one copy per wavelength): the modulator cells of the drawn chip are replaced by the four modulators of the port."
function light_module()
    c = LIGHT["cells"]; nn = 1 + maximum(maximum((x["root"], x["up"], x["dn"])) for x in c); src = Dict{Int,String}(); hub = Dict(D.off_dm(CFG, p, h, r) => 7p + h for p in 0:1 for h in 0:6 for r in 0:2)
    for x in c; i, r, u, d = x["bit"], x["root"], x["up"], x["dn"]; i >= 238 && continue
        if x["split"]; g = haskey(hub, i) ? " & ~dead[$(hub[i])]" : ""; src[u] = "g[$r] & drv[$i]$g"; src[d] = "g[$r] & ~drv[$i]$g"; else; src[r] = "drv[$i] ? g[$u] : g[$d]"; end; end
    for (a, n) in enumerate(LIGHT["switch_in"]); src[n] = "mod[$(a - 1)]"; end
    "module epic_light(input wire [237:0] drv, input wire [6:0] mod, input wire [13:0] dead, output wire [6:0] pd);\n wire [$(nn-1):0] g;\n" * join(" assign g[$n] = $e;\n" for (n, e) in sort(collect(src); by = first)) * join(" assign pd[$(i-1)] = g[$p];\n" for (i, p) in enumerate(LIGHT["switch_out"])) * "endmodule\n"
end
"Way of the light from port a to port b with the cell bits: cells passed, crossings, length (um)."
function light_way(bits, b)
    c = LIGHT["cells"]; byroot = Dict(x["root"] => x for x in c if !x["split"]); bybranch = Dict(x[k] => (x, k) for x in c if x["split"] for k in ("up", "dn")); n = LIGHT["switch_out"][b+1]; cells = 0; cr = 0; len = 0.0
    while true; q = get(LIGHT["nodes"], string(n), nothing); q !== nothing && (cr += q["crossings"]; len += q["len_um"])
        p = findfirst(==(n), LIGHT["switch_in"]); p !== nothing && return (port = p - 1, cells = cells, crossings = cr, len_um = len)
        if haskey(byroot, n); x = byroot[n]; cells += 1; n = bits[x["bit"]+1] == 1 ? x["up"] : x["dn"]; elseif haskey(bybranch, n); x = bybranch[n][1]; cells += 1; n = x["root"]; else; return nothing; end; end
end
cmd(op, a, b, x) = (op << 7) | (a << 4) | (b << 1) | x
function plan(J, rng; errors = true, badrow = nothing)
    steps = Tuple{Int,Int}[]; fr = Vector{Vector{Int}}(); want = Any[]; lost = Int[]; hop = Dict{Int,Any}(); M = Dict{String,Any}(); B = Dict(p => zeros(Int, 4, 4) for p in 1:4); flips = NTuple{4,Int}[]; nrx = zeros(Int, 7); circ = Dict{Int,Int}(); dead = 0
    mat(n) = get!(M, n) do; endswith(n, "^T") && return permutedims(mat(n[1:end-2])); bf16.(round.(randn(rng, 4, 4) .* 1.5, digits = 3)); end; hubof(a, b) = (r = D.drv_route(CFG, a, b, 0); r[1])
    function pkt(name, tag, route, gone)
        X = mat(name); w = words(header(0, tag, [(Int(d), Symbol(o)) for (d, o) in route]), X); push!(fr, symbols(w)); push!(steps, (2, length(fr) - 1)); nf = 0; H = Any[]
        for (i, (d, o)) in enumerate(route)
            gone && i > 1 && break; push!(H, (d, o, X, nf)); if errors && rand(rng) < J["errors"]["single_bits_per_hop"]; push!(flips, (d, nrx[d+1], rand(rng, 0:107), 1 << rand(rng, 0:3))); nf += 1; end; nrx[d+1] += 1
            o == "load" && (B[d] = X); X = o == "mul" ? matmul(X, B[d]) : o == "softmax" ? softmax4(X) : X; o == "answer" && push!(want, (tag, X, nf)) end
        gone ? push!(lost, tag) : (hop[tag] = H)
    end
    for s in J["program"]
        if haskey(s, "connect"); a, b = s["connect"]; push!(steps, (1, cmd(0, a, b, 0)))
        elseif haskey(s, "release"); push!(steps, (1, cmd(1, 0, s["release"], 0))); elseif haskey(s, "drain"); push!(steps, (3, s["drain"]))
        elseif haskey(s, "hub_dies"); dead |= 1 << hubof(s["hub_dies"]...); push!(steps, (4, dead)); elseif haskey(s, "report_hub"); push!(steps, (1, cmd(2, hubof(s["report_hub"]...), 0, 0)))
        elseif haskey(s, "send"); pkt(s["send"], s["tag"], s["route"], false); elseif haskey(s, "attention"); for q in 0:s["attention"]-1; pkt(get(s, "lost", false) || s["tag"] >= 30 ? "Q$(s["tag"])" : "Q$q", s["tag"] + q, s["route"], get(s, "lost", false)); end; end
    end
    (steps = steps, frames = fr, want = want, lost = lost, flips = flips, hop = hop, M = M)
end
function system(rtl, kind, J, dir; errors = true, skipreport = false, extra = NTuple{4,Int}[], table = exact_table(), wrongroute = false)
    mkpath(dir); P = plan(J, MersenneTwister(J["seed"]); errors); steps = [s for s in P.steps if !(skipreport && s[1] == 1 && s[2] >> 7 == 2)]; wrongroute && (steps[1] = (1, cmd(0, 0, 2, 0)); steps[2] = (1, cmd(0, 1, 1, 0)))
    T = J["link"]["symbol_ns"]; dly = J["link"]["light_delay_ns"]; w(f, v) = write(joinpath(dir, f), join(v, "\n") * "\n"); w("steps.hex", [string(o << 28 | v, base = 16) for (o, v) in steps]); w("frames.hex", [string(x, base = 16) for f in P.frames for x in [f; zeros(Int, 128 - length(f))]])
    fl = zeros(Int, 7 * 64 * 128); for (p, n, s, m) in [P.flips; extra]; fl[(p * 64 + n) * 128 + s + 1] ⊻= m; end; w("flips.hex", string.(fl, base = 16)); write(joinpath(dir, "optical_table.txt"), table); write(joinpath(dir, "optical_seed.hex"), "2a"); tile = kind == "optical" ? "tpu_tile_optical" : "tpu_tile"
    write(joinpath(dir, "tb.v"), light_module() * """
`timescale 1ns/1ps
module tb; reg clk = 0, clkd = 0, rst_n = 0; wire [237:0] drv; reg [13:0] dead = 0; reg sen = 0, sdi = 0; wire sdo, busy; wire [27:0] tx, pd, rx; reg [3:0] htx = 0; wire [4:1] err; integer t = 0;
  always #$(T / 2) clk = ~clk; always #25 clkd = ~clkd; assign tx[3:0] = htx; assign tx[27:20] = 0;
  genvar l, p; generate for (l = 0; l < 4; l = l + 1) begin : wl wire [6:0] m, d; for (p = 0; p < 7; p = p + 1) begin : g assign m[p] = tx[4*p+l]; assign pd[4*p+l] = d[p]; end epic_light light(.drv(drv), .mod(m), .dead(dead), .pd(d)); end
  for (p = 0; p < 7; p = p + 1) begin : ch rxchan #(.PORT(p), .DLY($dly)) c(.clk(clk), .light(pd[4*p+3:4*p]), .rx(rx[4*p+3:4*p])); end
  for (p = 1; p < 5; p = p + 1) begin : ti $tile u(.clk(clk), .rst_n(rst_n), .me(p[2:0]), .rx(rx[4*p+3:4*p]), .tx(tx[4*p+3:4*p]), .err(err[p]), .busy()); end endgenerate
  ocs_driver_core driver(.clk(clkd), .rst_n(rst_n), .sen(sen), .sdi(sdi), .sdo(sdo), .busy(busy), .drv(drv));
  reg [31:0] st [0:$(length(steps)-1)]; reg [3:0] fr [0:$(128 * length(P.frames) - 1)]; integer i, j; reg [9:0] ans; reg [237:0] dq = 0; reg run = 0;
  task command(input [8:0] c); integer b; begin for (b = 9; b >= 0; b = b - 1) begin sen <= 1; sdi <= (b == 9) ? 1'b0 : c[b]; @(negedge clkd); ans[b] = sdo; @(posedge clkd); end sen <= 0; sdi <= 0; repeat (3) @(posedge clkd); while (busy) @(posedge clkd); repeat (3) @(posedge clkd); end endtask
  always @(posedge clk) begin t <= t + 1; if (run) \$display("L %0d %h %h", t, tx, rx); if (run && drv !== dq) begin dq <= drv; \$display("V %0d %h", t, drv); end end
  initial begin \$readmemh("steps.hex", st); \$readmemh("frames.hex", fr); #333 rst_n = 1; repeat (4) @(posedge clk); run = 1;
    for (i = 0; i < $(length(steps)); i = i + 1) case (st[i][31:28])
      1: begin @(posedge clkd); command(st[i][8:0]); command(9'b11_111_111_0); \$display("C %0d %b", i, ans); repeat (4) @(posedge clk); end
      2: begin \$display("S %0d %0d", st[i][27:0], t); for (j = 0; j < 113; j = j + 1) begin @(posedge clk) #1 htx = j < 109 ? fr[128 * st[i][27:0] + j] : 0; end end
      3: repeat (st[i][27:0]) @(posedge clk);
      4: dead = st[i][13:0];
    endcase
    \$display("ERR %b", err); \$finish; end
endmodule
// photodiodes and receivers of a port: delay, then the wrong bits of flips.hex (frame, symbol after the start)
module rxchan #(parameter PORT = 0, parameter DLY = 9) (input wire clk, input wire [3:0] light, output wire [3:0] rx);
  reg [3:0] f [0:$(length(fl)-1)]; reg [3:0] d = 0; integer n = -1, s = -1; initial \$readmemh("flips.hex", f); always @(light) d <= #DLY light;
  always @(posedge clk) if (s < 0) begin if (d == 15) begin s <= 0; n <= n + 1; end end else s <= (s == 107) ? -1 : s + 1;
  assign #1 rx = (s >= 0 && n < 64) ? d ^ f[(PORT * 64 + n) * 128 + s] : d;
endmodule
"""); srcs = [joinpath(dir, "tb.v"), joinpath(rtl, tile * ".v"), joinpath(EO, "eic", "ocs_driver_core.v")]; kind == "optical" && push!(srcs, joinpath(@__DIR__, "optical_mul8.v"))
    run(Cmd(`iverilog -g2012 -s tb -o tb.vvp $srcs`; dir = dir)); out = split(read(Cmd(`vvp tb.vvp`; dir = dir), String), "\n"); L = [split(l) for l in out if startswith(l, "L ")]; dig(s, p) = parse(Int, s[7-p], base = 16)
    RX = [[dig(l[4], p) for l in L] for p in 0:6]; TX = [[dig(l[3], p) for l in L] for p in 0:6]; t0 = parse(Int, L[1][2]); FR = [frames(x) for x in RX]; F0 = [(i, f) for (i, f) in FR[1] if f.ok]
    got = [(f.tag, f.M, f.fixed_before + f.fixed_here) for (_, f) in F0]; ref = [l for l in out if startswith(l, "C ")]; refused = count(l -> split(l)[3][1] != '1', ref); err = occursin("1", last(split(first(l for l in out if startswith(l, "ERR")))))
    sent = Dict(deframe(P.frames[parse(Int, split(l)[2])+1][2:109]).tag => parse(Int, split(l)[3]) - t0 for l in out if startswith(l, "S ")); lat = Dict(f.tag => i + 109 - sent[f.tag] for (i, f) in F0 if haskey(sent, f.tag))
    bits = [(parse(Int, split(l)[2]) - t0, digits(parse(BigInt, split(l)[3], base = 16), base = 2, pad = 238)) for l in out if startswith(l, "V ")]
    (ok = got == P.want && refused == 0 && !err, answers = length(P.want), received = length(got), wrong = length(got) == length(P.want) ? count(got .!= P.want) : -1, lost_as_planned = P.lost, refused = refused, tile_error = err, corrected = sum(g[3] for g in got; init = 0), clocks = length(L), lat = lat, P = P, RX = RX, TX = TX, FR = FR, bits = bits, T = T)
end
if abspath(PROGRAM_FILE) == @__FILE__
    rtl = ARGS[1]; kind = length(ARGS) > 1 ? ARGS[2] : "electronic"; J = JSON.parsefile(length(ARGS) > 2 ? ARGS[3] : joinpath(@__DIR__, "ocs_tpu.json")); small(r) = Base.structdiff(r, NamedTuple{(:P, :RX, :TX, :FR, :bits, :lat, :T)})
    tf = joinpath(EO, "out", "fdtd", "optical_table.txt"); tab = kind == "optical" && isfile(tf) ? read(tf, String) : exact_table(); all_ok = true
    for (n, kw, want) in (("system", (;), true), ("control: hub failure not reported", (skipreport = true,), false), ("control: two wrong bits in one word", (extra = [(2, 3, 20, 1), (2, 3, 25, 4)], errors = false), false), ("control: wrong circuit", (wrongroute = true,), false))
        r = system(rtl, kind, J, joinpath(rtl, "sys_$(kind)_$(hash(n) % 1000)"); table = tab, kw...); global all_ok &= r.ok == want; println("$kind $n: ", r.ok ? "PASS" : "FAIL", r.ok == want ? " (as expected) " : " (NOT EXPECTED) ", small(r)); want && println("   clocks from first symbol sent to last received, by tag: ", sort(collect(r.lat)))
    end; exit(all_ok ? 0 : 1)
end
