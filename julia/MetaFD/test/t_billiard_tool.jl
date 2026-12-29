# Command line of the billiard device key (billiard_pic/tool/bk.c) against the register model in Julia behind the same two pipes as the simulated device, and once through the launcher bk_sim.jl against the Verilog.
isdefined(@__MODULE__, :QPAR) || include("billiard_quad_common.jl")
isdefined(@__MODULE__, :BKChip) || include(joinpath(QP, "asic", "model.jl"))
module BKSim; include(joinpath(@__DIR__, "..", "..", "..", "billiard_pic", "bk_sim.jl")); end

"Runs the tool on `lines`; the pipes are answered by the model with the simulated chips A (cavities 1 to 4) and B. Returns exit code, output, folder."
function tool_run(bk, d, lines)
    foreach(p -> (rm(p; force = true); run(`mkfifo $p`)), (joinpath(d, "c"), joinpath(d, "r"))); write(joinpath(d, "in.txt"), join(lines, "\n"))
    new(k) = BKChip([_ -> QH[1+4k+i] for i in 1:4], QCODE; noise = 1e-6, rng = Xoshiro(k + 1)); k = 0; chip = new(k)
    p = run(pipeline(Cmd(ignorestatus(`$bk -sim c r`); dir = d); stdin = joinpath(d, "in.txt"), stdout = joinpath(d, "out.txt"), stderr = joinpath(d, "err.txt")); wait = false)
    open(joinpath(d, "c"), "r") do c; open(joinpath(d, "r"), "w") do r
        while !eof(c)
            w = split(readline(c)); a = ""
            if w[1] == "S"; a = join(string.(bk_frame!(chip, parse.(UInt8, w[3:end]; base = 16)); base = 16, pad = 2), " ")
            elseif w[1] == "P"; chip = new(k)
            elseif w[1] == "C"; k = parse(Int, w[2]); chip = new(k)
            elseif w[1] == "T"; w[2] == "0" && chip.key !== nothing && (chip.key = nothing; bk_fail!(chip, "TAMPER"))
            elseif w[1] == "V"; a = "1500.0 2.5 100"; end
            println(r, a); flush(r); w[1] == "Q" && break
        end
    end; end
    wait(p); p.exitcode, read(joinpath(d, "out.txt"), String)
end

quad_tool("cc") && quad_tool("mkfifo") && @testset "billiard tool: every command against the model" begin
    d = mktempdir(); bk = BKSim.build_tool(d); R = regs(); said(o, c) = (L = split(o, "\n"); i = findfirst(==("bk> " * c), L); j = findnext(startswith("bk> "), L, i + 1); L[i+1:(j === nothing ? length(L) : j - 1)]); hexline(o, c) = said(o, c)[1]
    x, o = tool_run(bk, d, ["selftest", "enroll h.bin", "auth open door 7", "derive open door 7", "power", "! auth open door 7", "keygen h.bin", "AUTH   open door 7", "random 40", "tamper 0", "! auth a", "chip B", "! keygen h.bin", "get SCAN_MON.MISFIT", "", "# remark", "quit", "bogus"])
    @test x == 0; h = read(joinpath(d, "h.bin")); @test h[1:4] == codeunits("BKH2") && length(h) == 40 + 4length(QCODE.s) + mod(-4length(QCODE.s), 4); t = hexline(o, "auth open door 7"); @test length(t) == 64 && t == hexline(o, "AUTH   open door 7") != hexline(o, "derive open door 7")
    @test startswith(said(o, "! auth open door 7")[1], "no key  [1.500 ms, 2.50 mJ") && startswith(said(o, "! keygen h.bin")[1], "reading does not fit"); @test length.(said(o, "random 40")[1:2]) == [64, 16]; @test parse(Int, split(said(o, "get SCAN_MON.MISFIT")[2])[4]) > 1966; @test !occursin("bogus", o)
    c = BKChip([_ -> QH[1+i] for i in 1:4], QCODE; noise = 1e-6, rng = Xoshiro(1)); bk_command!(c, 1); @test t == bytes2hex(hmac_sha256(c.key, codeunits("authopen door 7")))                  # the answer is the HMAC with the key of chip A

    x, o = tool_run(bk, d, ["regs", "set SCAN.HALF 5", "get scan.half", "get SCAN", "! set SCAN.HALF 32", "! set SCAN.HALF five", "! set STATUS.BUSY 1", "! set NOPE 1", "! get SCAN.NOPE", "set 0x13 77", "get 0x13", "! auth a", "set IRQ.DONE 1", "get IRQ.ERR", "lockdown", "! set SCAN.HALF 3", "! enroll no.bin", "get SCAN.HALF", "! keygen missing.bin", "! random 257", "lock", "zeroize", "ambient -40", "! ambient 200", "! chip C", "! tamper 2"])
    @test x == 0; L = said(o, "regs"); @test count(startswith("0x"), L) == length(R); @test count(l -> occursin(r"^ +\d+:\d+ ", l), L) == sum(length(r["fields"]) for r in R) - 1                                                 # every register with every field, without the FIFO
    for r in R, f in r["fields"]; r["name"] == "FIFO" && continue; hi, lo = f["bits"]; f["access"] == "rwl" && @test any(l -> occursin(Regex("^ +$hi:$lo +$(f["name"]) +rwl +$(f["reset"])  "), l), L); end                    # the settings after a reset
    @test split(said(o, "get scan.half")[2])[4] == "5" && length(said(o, "get scan.half")) == 3; @test length(said(o, "get SCAN")) == 5 && occursin("0x07ae0528", said(o, "get SCAN")[1]); @test occursin("0x0000004d", said(o, "get 0x13")[1])
    @test split(said(o, "get IRQ.ERR")[2])[4] == "1"; @test startswith(said(o, "! set SCAN.HALF 3")[1], "refused") && startswith(said(o, "! set SCAN.HALF 32")[1], "bad argument") && startswith(said(o, "! enroll no.bin")[1], "refused") && !isfile(joinpath(d, "no.bin"))       # clearing one flag leaves the others

    x, o = tool_run(bk, d, ["trace on", "random 8", "trace off", "random 8", "! selftest", "auth", "bogus", "a"^600, "selftest"])
    @test x == 4; T = said(o, "random 8"); @test T[1] == "    MOSI 94 00 00 00 08  write LEN" && "    MOSI 82 00 00 00 05  write CMD" in T; m = [split(l, "MISO ")[2] for l in T if endswith(l, "read FIFO")]; @test length(m) == 2 && join(join(reverse(split(split(l, "  ")[1]))) for l in m) == T[end-1]       # frames as sent; what they carry is what is printed
    @test count("MOSI", o) == count(l -> occursin("MOSI", l), T); @test success(pipeline(ignorestatus(`$bk`); stderr = devnull)) == false && run(pipeline(ignorestatus(`$bk -spi /dev/null`); stderr = devnull)).exitcode == 100
end

quad_tool("iverilog") && quad_tool("cc") && quad_tool("mkfifo") && @testset "billiard tool: launcher with the control chip in Verilog" begin
    s = tempname(); write(s, "get ID\nset SCAN.HALF 5\nget SCAN.HALF\nselftest\nrandom 32\n! auth a\n"); o = tempname(); @test open(i -> BKSim.simulate(i; output = o), s) == 0; @test occursin("0x424b3032", read(o, String)) && count("\nok  [", read(o, String)) == 5
end
