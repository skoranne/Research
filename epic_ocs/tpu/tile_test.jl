# One TPU tile against the reference (Icarus Verilog): julia tile_test.jl RTLDIR [electronic|optical]
# Back to back frames; single wrong bits in every word position, double wrong bits (dropped), wrong address (dropped).
include("tpu_ref.jl"); using Random, Printf
"Frames in a stream of symbols: every start symbol found while no frame is open."
function frames(sy); out = Any[]; i = 1; while i <= length(sy); if sy[i] == 15 && i + 108 <= length(sy); push!(out, (i, deframe(sy[i+1:i+108]))); i += 109; else; i += 1; end; end; out; end
exact_table(; noise = 0.0) = string(noise, "\n", join((a * b for a in 0:15 for b in 0:15), "\n"), "\n")
function tile_run(rtl, kind, dir; seed = 1, n = 60, table = exact_table())
    mkpath(dir); rng = MersenneTwister(seed); me = 3; sy = zeros(Int, 40); want = Any[]; B = zeros(Int, 4, 4); fixes = 0; pos = shuffle(rng, 0:431)
    rnd() = bf16.(10.0^(4rand(rng) - 2) .* randn(rng, 4, 4) .* (rand(rng, 4, 4) .> 0.1))
    for t in 1:n
        op = t == 1 ? :load : rand(rng, (:load, :mul, :mul, :mul, :softmax, :echo)); X = op == :softmax ? bf16.(4 .* randn(rng, 4, 4)) : rnd(); kind_ = rand(rng, (0, 0, 1, 1, 6, 2, 3)); hops = [(kind_ == 3 ? 5 : me, op), (rand(rng, 0:6), :mul), (2, :answer), (0, :echo)]; tag = rand(rng, 0:255); corr = rand(rng, 0:9)
        s = symbols(words(header(1, tag, hops), X; corr)); flip(p) = (s[2+p÷4] ⊻= 1 << (3 - p % 4)); nfix = 0; good = kind_ != 3
        if kind_ == 1; flip(pop!(pos)); nfix = 1; elseif kind_ == 6; for w in 0:5; flip(72w + rand(rng, 0:71)); end; nfix = 6; elseif kind_ == 2; w = rand(rng, 0:5); a = rand(rng, 0:71); flip(72w + a); flip(72w + (a + rand(rng, 1:71)) % 72); good = false; end
        append!(sy, s); append!(sy, zeros(Int, op == :softmax || t == n ? 230 : rand(rng, 100:180))); good || continue
        op == :load && (B = X); Y = op == :mul ? matmul(X, B) : op == :softmax ? softmax4(X) : X; push!(want, (hops[2][1], me, tag, hops[2][2], corr + nfix, Y))
    end
    open(io -> foreach(x -> println(io, string(x, base = 16)), sy), joinpath(dir, "rx.hex"), "w"); write(joinpath(dir, "optical_table.txt"), table); write(joinpath(dir, "optical_seed.hex"), string(seed, base = 16))
    write(joinpath(dir, "tb.v"), """
`timescale 1ns/1ps
module tb; reg clk = 0, rst_n = 0; reg [3:0] rx = 0; wire [3:0] tx; wire err, busy; reg [3:0] s [0:$(length(sy)-1)]; integer i;
  always #10 clk = ~clk; tpu_tile$(kind == "optical" ? "_optical" : "") dut(.clk(clk), .rst_n(rst_n), .me(3'd$me), .rx(rx), .tx(tx), .err(err), .busy(busy));
  initial begin \$readmemh("rx.hex", s); #95 rst_n = 1; for (i = 0; i < $(length(sy)); i = i + 1) begin @(posedge clk) #1 rx = s[i]; \$write("%h", tx); end \$display(""); \$display("ERR %b", err); \$finish; end
endmodule
"""); srcs = [joinpath(dir, "tb.v"), joinpath(rtl, "tpu_tile$(kind == "optical" ? "_optical" : "").v")]; kind == "optical" && push!(srcs, joinpath(@__DIR__, "optical_mul8.v"))
    run(Cmd(`iverilog -g2012 -s tb -o tb.vvp $srcs`; dir = dir)); out = read(Cmd(`vvp tb.vvp`; dir = dir), String); l = split(out, "\n"); tx = [parse(Int, ch, base = 16) for ch in first(x for x in l if length(x) > 500)]
    got = [(f.dst, f.src, f.tag, f.op, f.fixed_before, f.M) for (_, f) in frames(tx) if f.ok]; w = [(a, b, c, OPS[d], e, M) for (a, b, c, d, e, M) in want]
    bad = length(got) == length(w) ? count(got .!= w) : -1; (ok = got == w, frames = n, answers = length(got), expected = length(w), wrong = bad, first_bad = bad > 0 ? findfirst(got .!= w) : 0, got = got, want = w)
end
if abspath(PROGRAM_FILE) == @__FILE__
    for kind in (length(ARGS) > 1 ? (ARGS[2],) : ("electronic", "optical")), seed in 1:2; r = tile_run(ARGS[1], kind, joinpath(ARGS[1], "t_$(kind)_$seed"); seed); println("tile $kind seed $seed: ", r.ok ? "PASS" : "FAIL", " ", Base.structdiff(r, (got = 0, want = 0))); end
end
