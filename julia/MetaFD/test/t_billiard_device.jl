# The complete device key in simulation: driver in C (billiard_pic/asic), SPI, control chip in Verilog (billiard_pic/rtl), photonic chip as a model in real numbers (billiard_pic/sim). Two devices run side by side: one
# under the example program demo.c, one driven from here and checked with SHA.jl. About 1.5 min. Skips if iverilog or a C compiler is missing.
isdefined(@__MODULE__, :QPAR) || include("billiard_quad_common.jl")

quad_tool("iverilog") && quad_tool("cc") && quad_tool("mkfifo") && @testset "quad: driver in C against the whole device" begin
    d = mktempdir(); sim = abspath(joinpath(QP, "sim")); r = abspath(QR); cp(joinpath(r, "rom"), joinpath(d, "rom")); for c in ("A", "B"); cp(joinpath(sim, "chip_$c.txt"), joinpath(d, "chip_$c.txt")); end; K = QPAR["BK_K"]
    cd(d) do
        run(`iverilog -g2005 -I $r -o dev $(joinpath(sim, "chip_sim.v")) $(joinpath(sim, "photonics.v")) $(joinpath.(r, filter(f -> endswith(f, ".v") && f != "tb.v", readdir(r))))`); run(`cc -std=c99 -Wall -Wextra -Werror -O1 -o demo $(joinpath(sim, "demo.c")) $(joinpath(sim, "pipe_spi.c")) $(joinpath(QP, "asic", "billiard_key.c"))`)
        a = mkdir("a"); b = mkdir("b"); for q in (a, b); foreach(f -> symlink(joinpath(d, f), joinpath(q, f)), ("dev", "demo", "rom", "chip_A.txt", "chip_B.txt")); run(`mkfifo $q/cmd.pipe $q/rsp.pipe`); end
        jobs = [run(pipeline(Cmd(`vvp dev`; dir = a); stdout = devnull); wait = false), run(pipeline(ignorestatus(Cmd(`./demo cmd.pipe rsp.pipe`; dir = a)); stdout = "$a/log.txt"); wait = false)]
        p = run(pipeline(Cmd(`vvp dev`; dir = b); stdout = devnull); wait = false); wr = open("$b/cmd.pipe", "w"); rd = open("$b/rsp.pipe", "r"); ask(s) = (println(wr, s); flush(wr); readline(rd))
        w!(a, v) = ask("S 5 " * join(string.([0x80 | a; reinterpret(UInt8, [hton(UInt32(v))])]; base = 16), " ")); rg(a) = parse(UInt32, join(split(ask("S 6 $(string(a; base = 16)) 0 0 0 0 0"))[3:6]); base = 16); op(c) = (w!(0x04, 0xffffffff); w!(2, c); while rg(3) & 2 != 0; ask("W 50"); end; rg(4)); get(n) = reinterpret(UInt8, [rg(0x15) for _ in 1:n÷4])
        w!(0x17, 1 + 1 << 16); @test rg(0) == 0x424B3032; @test op(1) == 0 && rg(0x16) >> 16 == 8 + K + mod(-K, 4) + 32; h = get(rg(0x16) >> 16); k = split(ask("K")); key = hex2bytes(k[1]); n = parse.(Int, k[2:end])                 # what the chip did, checked with SHA.jl
        @test key == sha256([codeunits("billiard key 2"); reinterpret(UInt8, Int8.(n))]) && h[1:8] == [codeunits("BKH2"); UInt8[1, K, 0, 0]] && h[end-31:end] == hmac_sha256(key, [codeunits("check"); h[1:end-32]]); wo = reinterpret(Int8, h[9:8+K]); @test length(unique(wo)) > 10
        x = qcoord(QH[2]); @test cor(n .+ wo ./ 256, x) > 0.99                              # cavity 1 of chip A as simulated by the field solver, through heaters, noise, converters and fit
        m = rand(Xoshiro(9), UInt8, 72); for (o, lab) in ((3, "derive"), (4, "auth")); foreach(i -> w!(0x15, reinterpret(UInt32, m[i:i+3])[1]), 1:4:72); w!(0x14, 70); @test op(o) == 0 && get(32) == hmac_sha256(key, [codeunits(lab); m[1:70]]); end
        w!(0x14, 100); @test op(5) == 0 && rg(0x16) >> 16 == 128; z = get(128); @test length(unique(z)) > 70 && 400 < sum(count_ones, z) < 624; w!(0x18, 3 + 177 << 16); @test op(5) == 1 << 5 && rg(0x16) >> 16 == 0; @test op(7) == 1 << 5                       # health limits too tight: refused, nothing given out
        w!(0x18, 11 + 177 << 16); w!(0x14, 256); w!(2, 5); ask("W 188"); w!(0x18, 2 + 177 << 16); while rg(3) & 2 != 0; ask("W 20"); end; @test rg(4) == 1 << 5 && rg(0x16) >> 16 == 0                                        # alarm after the start-up test, while bytes are made: all of them withheld
        w!(0x11, 40 + 1966 << 16); put(h) = foreach(i -> w!(0x15, reinterpret(UInt32, h[i:i+3])[1]), 1:4:length(h)); q = copy(h); q[20] ⊻= 1; put(q); @test op(2) == 1 << 4 && rg(3) & 16 == 0 && all(==('0'), split(ask("K"))[1]); put(h); @test op(2) == 0 && hex2bytes(split(ask("K"))[1]) == key       # one bit of the offsets changed: no key; the true ones: the key
        w!(0x15, 1); @test op(2) == 1 << 4 && rg(3) & 16 == 0 && all(==('0'), split(ask("K"))[1]); ask("Q"); close(wr); wait(p); foreach(wait, jobs); L = readlines("$a/log.txt"); L[end] == "all steps as expected" || foreach(println, L); @test L[end] == "all steps as expected" && count(l -> occursin("| ", l), L) == 10
    end
end
