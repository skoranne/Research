# Control chip of the billiard device key (billiard_pic/asic, billiard_pic/rtl). References: the integer loop model and the register model in Julia against the Verilog (iverilog), and the C driver
# (compiled here) against the same model with simulated chips. Skips what needs iverilog or a C compiler if there is none.
using MetaFD, Random, Statistics, LinearAlgebra, SpecialFunctions, SparseArrays, TOML
for f in ("fdtd2d_te.jl", "pic2d.jl", "pic_trans.jl", "pic_thermal.jl", "billiard.jl", "billiard_wave.jl", "billiard_pic.jl", "billiard_lock.jl", "billiard_quad.jl"); addon(f); end
const ASIC = joinpath(@__DIR__, "..", "..", "..", "billiard_pic", "asic"); const RTL = joinpath(ASIC, "..", "rtl"); include(joinpath(ASIC, "model.jl"))
asic_tool(n) = Sys.which(n) !== nothing

@testset "asic: generated files are up to date" begin
    R = check(regs()); d = mktempdir(); generate(d, d, d); for (a, b) in (("bk_regs.v", RTL), ("billiard_key_regs.h", ASIC), ("billiard_key_map.c", ASIC), ("billiard_key_regs.tex", joinpath(ASIC, "..", "..", "LaTeX")), ("billiards_tab_regs.tex", joinpath(ASIC, "..", "..", "LaTeX"))); @test read(joinpath(d, a)) == read(joinpath(b, a)); end
    bad = deepcopy(R); push!(bad[2]["fields"], Dict("name" => "X", "bits" => [1, 0], "access" => "rw", "reset" => 0, "desc" => "")); @test_throws ErrorException check(bad)
end

asic_tool("iverilog") && @testset "asic: Verilog of the loop against the model" begin
    g = Xoshiro(2); d = mktempdir(); V = NTuple{8, Int}[]; O = Tuple{Int, Bool}[]; r = bk_ring(2π * BK.R, 2.154, 0.05, 0.044)
    for run in 1:12
        tr, pm, sh, wi, n, c0 = run <= 2 ? (0, 64, 4, 26, 64, 32768) : (rand(g, -500:500), rand(g, 0:3000), rand(g, 0:9), rand(g, 0:255), rand(g, 1:80), run == 5 ? 65000 : run == 6 ? 500 : rand(g, 0:65535)); run in (5, 6) && (sh = 3; pm = 0; tr = 0); s = BKLoop(c0); c = c0
        push!(V, (1, 0, 0, tr, pm, sh, wi, n)); push!(O, (c0, false)); V[end] = (1, c0 >> 12, c0 & 4095, tr, pm, sh, wi, n)
        for k in 1:400; a, b = run <= 4 ? (p = bk_ports(r, 15.0 + (c - c0) * 600 / 65536); (round(Int, 3600p.drop), round(Int, 3600p.through))) : run == 5 ? (3000, 900) : run == 6 ? (900, 3000) : run <= 8 ? (rand(g, 0:4095), rand(g, 0:4095)) : (x = rand(g, 0:3900); (x, clamp(x + rand(g, -90:90), 0, 4095)))
            c = bk_loop_step(s, a, b; trim = tr, shift = sh, window = wi, pmin = pm, n); push!(V, (0, a, b, tr, pm, sh, wi, n)); push!(O, (c, s.locked)); end
    end
    write(joinpath(d, "in.txt"), join((join(v, " ") for v in V), "\n") * "\n")
    write(joinpath(d, "tb.v"), """module tb; reg clk = 0, rst_n = 0, start = 0, run = 0; integer a, b, s, t, p, h, w, n, f, o, k; wire [15:0] code; wire locked; always #5 clk = !clk;
bk_lock u (.clk(clk), .rst_n(rst_n), .start(start), .run(run), .valid(run), .drop(b[11:0]), .thru(p[11:0]), .trim(t[12:0]), .pmin(h[12:0]), .shift(w[3:0]), .window(n[7:0]), .count(o[7:0]), .code0({b[3:0], p[11:0]}), .code(code), .locked(locked));
integer fi, fo; initial begin fi = \$fopen("in.txt", "r"); fo = \$fopen("out.txt", "w"); @(negedge clk) rst_n = 1; while (\$fscanf(fi, "%d %d %d %d %d %d %d %d", a, b, p, t, h, w, n, o) == 8) begin start = a; run = !a; @(negedge clk) \$fdisplay(fo, "%0d %0d", code, locked); end \$fclose(fo); \$finish; end endmodule""")
    cd(d) do; run(`iverilog -g2005 -o tb tb.v $(joinpath(RTL, "bk_lock.v"))`); run(pipeline(`vvp tb`; stdout = devnull)); end
    L = [parse.(Int, split(l)) for l in readlines(joinpath(d, "out.txt"))]; @test length(L) == length(O); @test all(l == [c, k] for (l, (c, k)) in zip(L, O)); @test any(last, O) && !all(last, O); @test any(==(65535) ∘ first, O) && any(==(0) ∘ first, O)          # both stops reached
end

"The top level driven over SPI, converters at zero: `P` holds (op, a, b): op 0 write a := b, 1 read a, 2 wait b clocks, 3 pin tamper := b, 4 converters show a test pattern (b = 1) or zero, 5 light on or off, 6 outputs, 7 ring offset. Returns the values read."
function asic_rtl(P)
    d = mktempdir(); cp(joinpath(RTL, "rom"), joinpath(d, "rom")); write(joinpath(d, "in.txt"), join((join(p, " ") for p in P), "\n") * "\n")
    write(joinpath(d, "tb.v"), """module tb; reg clk = 0, rst_n = 0, sclk = 0, cs_n = 1, mosi = 0, tamper_n = 1, light = 1, pat = 0; always #10 clk = !clk; wire miso, oe, irq_n, ready, la, tap, gain, ae; wire [3:0] ov; wire [1:0] cav; wire [15:0] code; wire [11:0] ot, rt; wire signed [12:0] off; wire [83:0] heat;
reg av = 0; reg [159:0] adc = 0; integer i, j; wire [11:0] dr = light ? 1500 + (16'h9000 - code) / 16 : 5, th = light ? 1500 : 5; always @(posedge clk) begin av <= ae; for (i = 0; i < 20; i = i + 1) begin j = pat ? 30 * \$cos(6.283185307 * heat[14*(i%6) +: 14] / 12600.0 + i) : 0; adc[8*i +: 8] <= j; end end
bk_top u (.clk(clk), .rst_n(rst_n), .sclk(sclk), .cs_n(cs_n), .mosi(mosi), .miso(miso), .miso_oe(oe), .irq_n(irq_n), .ready(ready), .tamper_n(tamper_n), .pd_valid(1'b1), .pd_drop(dr), .pd_thru(th), .t_oven(12'd1234), .t_ring(12'd2345), .oven_on(ov), .laser_on(la), .tap_on(tap), .gain(gain), .cavity(cav), .laser_code(code), .oven_temp(ot), .ring_temp(rt), .ring_off(off), .heat(heat), .adc_en(ae), .adc_valid(av), .adc(adc));
integer op, a, b, k, fi, fo; reg [39:0] w; reg [47:0] q; task bit_(input v); begin mosi = v; #100 sclk = 1; #100 sclk = 0; end endtask
initial begin fi = \$fopen("in.txt", "r"); fo = \$fopen("out.txt", "w"); #55 rst_n = 1; #100; while (\$fscanf(fi, "%d %d %d", op, a, b) == 3) case (op)
 0: begin w = {1'b1, a[6:0], b[31:0]}; cs_n = 0; #100; for (k = 39; k >= 0; k = k - 1) bit_(w[k]); #100 cs_n = 1; #200; end
 1: begin w = {1'b0, a[6:0], 32'd0}; cs_n = 0; #100; for (k = 0; k < 48; k = k + 1) begin mosi = k < 8 ? w[39-k] : 1'b0; #100 q = {q[46:0], miso}; sclk = 1; #100 sclk = 0; end #100 cs_n = 1; #200 \$fdisplay(fo, "%0d", q[31:0]); end
 2: repeat (b) @(posedge clk); 3: begin tamper_n = b; #100; end 4: pat = b; 5: light = b; 6: \$fdisplay(fo, "%0d", {irq_n, la, tap, gain, ov}); 7: \$fdisplay(fo, "%0d", off); endcase
 \$fclose(fo); \$finish; end endmodule""")
    cd(d) do; run(`iverilog -g2005 -I $(abspath(RTL)) -o tb tb.v $(abspath.(joinpath.(RTL, ["bk_top.v", "bk_regs.v", "bk_spi.v", "bk_lock.v", "bk_burst.v", "bk_fit.v", "bk_math.v", "bk_crypt.v", "bk_sha256.v", "billiard_channel.v"])))`); run(pipeline(`vvp tb`; stdout = devnull)); end; parse.(Int, readlines(joinpath(d, "out.txt")))
end

asic_tool("iverilog") && @testset "asic: Verilog of the top level over SPI" begin
    g = Xoshiro(6); R = regs(); A = Dict(r["name"] => r["addr"] for r in R); w(n, v) = (0, A[n], reinterpret(Int32, UInt32(v))); rd(n) = (1, A[n], 0); C = BKChip([f -> zeros(ComplexF64, 5, 3)], BKCode(ones(ComplexF64, 5, 3), ones(ComplexF64, 15, 1), 1e-3))
    P = NTuple{3, Int}[]; want = Int[]; names = [r["name"] for r in R if any(f -> f["access"] in ("rw", "rwl"), r["fields"])]          # settings: random writes, the same reads from the Verilog and from the model
    for round in 1:3, n in shuffle(g, names); v = rand(g, UInt32) & ~(n == "CTRL" ? UInt32(7) : UInt32(0)); push!(P, w(n, v), rd(n)); bk_word!(C, A[n], v); push!(want, bk_peek(C, R[findfirst(r -> r["name"] == n, R)])); round == 2 && n == names[1] && (push!(P, w("LOCKDOWN", 1)); bk_word!(C, A["LOCKDOWN"], UInt32(1))); end
    for n in ("ID", "LOCKDOWN"); push!(P, rd(n)); push!(want, bk_peek(C, R[findfirst(r -> r["name"] == n, R)])); end; push!(P, rd("TEMP_MON"), (1, 0x7f, 0), rd("CMD")); push!(want, 1234 + 2345 << 16, 0, 0); @test asic_rtl(P) == want
    S = [w("OVEN_SET", 40 << 16), w("LOCK_CFG", 4 + 26 << 8 + 16 << 16), w("LOCK_START", 0x8800 + 400 << 16), w("SCAN", 7 + 1 << 8 + 300 << 16), w("FRAMES", 100), w("SETTLE", 1 + 1 << 8), w("IRQ_EN", 3)]; st(x, k) = (x >> k) & 1; two = w("CAVITY", 2 + 1 << 8); on = (4, 0, 1)
    x = asic_rtl([S; two; on; w("CMD", 1); (2, 0, 60); rd("STATUS"); (6, 0, 0); (2, 0, 26000); rd("STATUS"); (6, 0, 0); (2, 0, 30000); rd("STATUS"); rd("ERR"); rd("IRQ"); (6, 0, 0); w("IRQ", 1); (6, 0, 0); rd("FIFO_STAT"); rd("FIFO"); rd("FIFO"); w("CMD", 15); rd("STATUS"); rd("FIFO_STAT"); w("CMD", 3); rd("ERR")])                # enrolment of two cavities on a pattern
    @test st(x[1], 1) == 1 && (x[1] >> 8) & 7 == 1 && (x[1] >> 12) & 3 == 0 && x[2] == 0xe1; @test (x[3] >> 12) & 3 == 1 && x[4] == 0xe2                                      # first oven, then the second one alone
    @test st(x[5], 0) == 1 && st(x[5], 4) == 1 && st(x[5], 1) == 0 && x[6] == 0 && x[7] & 1 == 1; @test x[8] == 0 && x[9] == 0x80; @test x[10] >> 16 == 124 && x[11] == 0x32484B42 && x[12] == 2 + 42 << 8; @test st(x[13], 4) == 0 && x[14] >> 16 == 0; @test x[15] == 1 << 6
    x = asic_rtl([S; w("CAVITY", 1 + 1 << 16); w("CMD", 1); (2, 0, 60000); rd("ERR"); rd("STATUS"); w("ERR", 1023); w("CAVITY", 1); w("CMD", 1); (2, 0, 40000); rd("ERR"); rd("STATUS"); rd("SCAN_MON"); (5, 0, 0); w("ERR", 1023); w("CMD", 6); (2, 0, 9000); rd("ERR"); rd("STATUS"); w("ERR", 1023); w("CMD", 1); (2, 0, 40000); rd("ERR"); rd("STATUS"); (5, 0, 1); w("ERR", 1023); w("CMD", 6); (2, 0, 9000); rd("ERR"); rd("STATUS")])
    @test x[1] == 1 << 9 && st(x[2], 4) == 0; @test x[3] == 1 << 3 && st(x[4], 4) == 0 && x[5] >> 16 == 65535; @test x[6] == 1 << 2 && st(x[7], 1) == 0; @test x[8] == 1 << 2 && st(x[9], 4) == 0; @test x[10] == 0 && st(x[11], 1) == 0                                                             # no signal: heaters not found, enrolment refused; no light: no lock; light again
    body = [codeunits("BKH2"); UInt8[1, 42, 0, 0]; zeros(UInt8, 44)]; zk = sha256([codeunits("billiard key 2"); zeros(UInt8, 42)]); blk = [body; hmac_sha256(zk, [codeunits("check"); body])]; put = [w("FIFO", reinterpret(UInt32, blk[i:i+3])[1]) for i in 1:4:length(blk)]
    open_ = w("SCAN", 7 + 1 << 8 + 65535 << 16); gen = [w("ERR", 1023); put; w("CMD", 2); (2, 0, 150000); rd("ERR"); rd("STATUS"); rd("SCAN_MON")]
    x = asic_rtl([S; open_; w("CAVITY", 1); gen; w("LOCKDOWN", 1); gen; w("CMD", 1); (2, 0, 40000); rd("ERR")])
    @test x[1] == 1 << 3 && st(x[2], 4) == 0 && x[3] >> 16 == 65535; @test x[4] == 1 << 4 && st(x[5], 4) == 0 && x[6] == 0; @test x[7] & (1 << 3) != 0          # no signal, SCAN.MAX opened, helper data of zeros with their own check value: no key, since the limit is fixed; after the lock-down the same looks like a failed check and no misfit is shown
    x = asic_rtl([S; w("CAVITY", 1); w("SETTLE", 1 + 200 << 8); w("LOCK_START", 0x8800 + 30000 << 16); on; w("CMD", 1); (2, 0, 9000); rd("STATUS"); (5, 0, 0); (2, 0, 120000); rd("ERR"); rd("STATUS")]); @test (x[1] >> 8) & 7 == 4 && st(x[1], 3) == 1; @test x[2] == 1 << 2 && st(x[3], 4) == 0      # light goes out after the lock, before the reading: nothing is read
    x = asic_rtl([S; w("CAVITY", 1); on; w("CMD", 1); w("CMD", 5); (2, 0, 40000); rd("ERR"); rd("STATUS"); (3, 0, 0); (2, 0, 9); (3, 0, 1); rd("STATUS"); rd("ERR"); w("ERR", 1023); w("CMD", 9); rd("ERR"); w("ERR", 1023); w("LOCKDOWN", 2); w("CMD", 1); rd("ERR"); w("ERR", 1023); w("FIFO", 0x11223344); rd("FIFO_STAT"); w("CMD", 2); rd("ERR"); rd("FIFO_STAT"); w("ERR", 1023); w("CMD", 5); (2, 0, 60); (6, 0, 0); (2, 0, 12000); rd("ERR")])
    @test x[1] == 1 && st(x[2], 4) == 1; @test st(x[3], 4) == 0 && x[4] == 1 | 1 << 7; @test x[5] == 2; @test x[6] == 1 << 8; @test x[7] == 4 && x[8] == 1 << 4 && x[9] == 0; @test x[10] & 0x7f == 0x50 && x[11] == 1 << 5                                      # busy, tamper, unknown command, closed enrolment, broken helper data, a source without noise
end

asic_tool("cc") && @testset "asic: C driver against the model" begin
    d = mktempdir(); so = joinpath(d, "bk.so"); run(`cc -std=c99 -Wall -Wextra -Werror -O1 -shared -fPIC -o $so $(joinpath(ASIC, "billiard_key.c"))`); o = joinpath(@__DIR__, "..", "results", "billiard", "copies"); mat(v) = reshape(complex.(v[1:60], v[61:120]), 10, 6)
    load_(i) = (q = TOML.parsefile(joinpath(o, "lock_$i.toml")); F = (0, 3, -3, 10, -10, 30, -30, 60, -60); H = [mat(q["f$f"]) for f in F]; x -> sum(H[a] .* prod((x - F[b]) / (F[a] - F[b]) for b in eachindex(F) if b != a) for a in eachindex(F)))      # the field at any frequency within 60 GHz, by interpolation
    H0 = load_(0)(0.0); J = reduce(hcat, [(q = TOML.parsefile(joinpath(o, "shape_$i.toml")); vec(bp_align(H0, reshape(complex.(q["re"], q["im"]), 10, 6)) .- H0)) for i in 1:13]); code = BKCode(H0, 5.0 .* J, 5e-5); chip = Ref{Any}(BKChip(load_.(1:4), code; miss = 13.0, noise = 1e-6, rng = Xoshiro(1)))
    cut = Ref(0)                                                                         # cut: the frame with this number fails
    xf(::Ptr{Cvoid}, tx::Ptr{UInt8}, rx::Ptr{UInt8}, n::Csize_t)::Cint = ((chip[] === nothing || (cut[] -= 1) == 0) && return Cint(1); copyto!(unsafe_wrap(Array, rx, n), bk_frame!(chip[], copy(unsafe_wrap(Array, tx, n)))); Cint(0)); cb = @cfunction($xf, Cint, (Ptr{Cvoid}, Ptr{UInt8}, Ptr{UInt8}, Csize_t))
    D = Ref((Base.unsafe_convert(Ptr{Cvoid}, cb), C_NULL, C_NULL, UInt32(500))); lib = Base.Libc.Libdl.dlopen(so); f(n) = Base.Libc.Libdl.dlsym(lib, n); c0(n) = ccall(f(n), Cint, (Ptr{Cvoid},), D)
    GC.@preserve cb begin
        @test c0(:bk_open) == 0; h = zeros(UInt8, 512); n = Ref{Csize_t}(0); @test ccall(f(:bk_enroll), Cint, (Ptr{Cvoid}, Ptr{UInt8}, Ptr{Csize_t}), D, h, n) == 0; h = h[1:n[]]; @test h[1:4] == codeunits("BKH2") && length(h) == 40 + 4length(code.s) + mod(-4length(code.s), 4); k1 = copy(chip[].key)
        gen(h) = ccall(f(:bk_keygen), Cint, (Ptr{Cvoid}, Ptr{UInt8}, Csize_t), D, h, length(h)); mac(s, m) = (t = zeros(UInt8, 32); r = ccall(f(s), Cint, (Ptr{Cvoid}, Ptr{UInt8}, Csize_t, Ptr{UInt8}), D, m, length(m), t); (r, t)); msg = UInt8.(1:29)
        a = mac(:bk_auth, msg); @test a[1] == 0 && a[2] == hmac_sha256(k1, [codeunits("auth"); msg]); b = mac(:bk_derive, msg); @test b[1] == 0 && b[2] != a[2]; @test c0(:bk_zeroize) == 0 && chip[].key === nothing; @test mac(:bk_auth, msg)[1] == -11
        for miss in (-25.0, -9.0, 0.0, 13.0, 31.0); chip[].miss = miss; @test gen(h) == 0 && chip[].key == k1; @test abs(4.0 * (Int(bk_get(chip[], "SCAN_MON", "BEST")) - 10) + miss) <= 3.0; end; @test mac(:bk_auth, msg) == a              # the fine step finds the enrolment frequency
        chip[].miss = 70.0; @test gen(h) == -8; wr(a, v) = ccall(f(:bk_write), Cint, (Ptr{Cvoid}, UInt8, UInt32), D, a, v); rr(a) = (v = Ref{UInt32}(0); ccall(f(:bk_read), Cint, (Ptr{Cvoid}, UInt8, Ptr{UInt32}), D, a, v); v[])
        @test wr(0x11, 40 | 10 << 8 | 65535 << 16) == 0 && gen(h) == -8 && chip[].key === nothing && rr(0x12) >> 16 > BK_MISFIT_MAX; @test wr(0x11, 40 | 10 << 8 | 1966 << 16) == 0                          # SCAN.MAX can lower the limit of the misfit, not raise it
        chip[].miss = 0.0; x = copy(h); x[end] ⊻= 1; @test gen(x) == -9; x = copy(h); x[12] ⊻= 0x01; @test gen(x) == -9; @test gen(h[1:end-1]) == -1; @test chip[].key === nothing
        chip[].dark = true; @test gen(h) == -15 && chip[].key === nothing && ccall(f(:bk_enroll), Cint, (Ptr{Cvoid}, Ptr{UInt8}, Ptr{Csize_t}), D, zeros(UInt8, 512), n) == -15; chip[].dark = false; n[] = length(h); @test unsafe_string(ccall(f(:bk_text), Cstring, (Cint,), -15)) == "phase heater not calibrated or no light"       # calibration failed: an error, not a key
        @test gen(h) == 0; cut[] = 6; @test mac(:bk_auth, msg)[1] == -2 && 0 < length(chip[].fin) < 32; @test mac(:bk_auth, msg) == a; cut[] = 6; @test mac(:bk_auth, msg)[1] == -2; @test gen(h) == 0 && chip[].key == k1             # a transfer that broke off leaves bytes in the chip: not mixed with the next input
        r = zeros(UInt8, 100); rnd() = ccall(f(:bk_random), Cint, (Ptr{Cvoid}, Ptr{UInt8}, Csize_t), D, r, 100); @test rnd() == 0 && length(unique(r)) > 50; chip[].weak = true; @test rnd() == -10 && c0(:bk_selftest) == -10; chip[].weak = false; @test c0(:bk_selftest) == 0
        @test gen(h) == 0 && rr(0x12) >> 16 > 0; lk(a, b) = ccall(f(:bk_lockdown), Cint, (Ptr{Cvoid}, Cint, Cint), D, a, b); @test lk(1, 1) == 0; chip[].miss = 70.0; @test gen(h) == -9 && rr(0x12) == 0 && chip[].key === nothing; chip[].miss = 0.0; @test gen(h) == 0 && chip[].key == k1 && rr(0x12) >> 16 > 0     # after the lock-down a reading that does not fit looks like a failed check, and its misfit is not shown
        @test lk(1, 1) == 0; ccall(f(:bk_write), Cint, (Ptr{Cvoid}, UInt8, UInt32), D, 0x11, 0); @test bk_get(chip[], "SCAN", "HALF") == 10; @test ccall(f(:bk_enroll), Cint, (Ptr{Cvoid}, Ptr{UInt8}, Ptr{Csize_t}), D, zeros(UInt8, 512), n) == -13
        chip[] = BKChip(load_.(5:8), code; noise = 1e-6, rng = Xoshiro(2)); @test gen(h) == -8 && chip[].key === nothing; bk_set!(chip[], "ID", "ID", 0x424B3031); @test c0(:bk_open) == -3; @test unsafe_string(ccall(f(:bk_text), Cstring, (Cint,), -8)) == "reading does not fit the helper data"; chip[] = nothing; @test c0(:bk_open) == -2                      # helper data of another chip; dead bus
    end
end
