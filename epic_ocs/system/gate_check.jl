# The tile as laid out, simulated: netlist from the final DEF of the die (repeaters, clock tree, hold cells, diodes), cell functions from the Liberty file
# of the kit, same bench and same answers as tile_check.jl. Zero delay: function only, timing is run_tiles.jl sta.
#   julia -t 4 --project=$HOME/GITHUB/bsc_julia gate_check.jl kaporin|gdn|tpu [controls]
length(ARGS) > 0 && ARGS[1] == "tpu" ? include(joinpath(@__DIR__, "..", "tpu", "tile_test.jl")) : include(joinpath(@__DIR__, "tile_check.jl"))
const LIB = joinpath(homedir(), ".volare/sky130A/libs.ref/sky130_fd_sc_hd/lib/sky130_fd_sc_hd__tt_025C_1v80.lib"); const P0 = "sky130_fd_sc_hd__"
"cell -> (output pin => function), from the Liberty file"
function functions(used)
    F = Dict{String,Dict{String,String}}(); cell = ""; pin = ""
    for l in eachline(LIB)
        m = match(r"^\s*cell\s*\(\"?(\w+)\"?\)", l); m !== nothing && (cell = m[1]; pin = ""; continue)
        m = match(r"^\s*pin\s*\(\"?(\w+)\"?\)", l); m !== nothing && (pin = m[1]; continue)
        m = match(r"^\s*function\s*:\s*\"(.*)\"", l); m !== nothing && cell in used && (get!(F, cell, Dict{String,String}())[pin] = m[1])
    end
    F
end
function netlist(def, top; break_ = 0)                             # break_ = k > 0: the k-th fifth of the logic gates has its middle gate inverted
    comp = Dict{String,String}(); con = Dict{String,Vector{Tuple{String,String}}}(); ports = Tuple{String,String}[]; sec = ""; net = ""; nid = Dict{String,Int}(); body = false
    for l in eachline(def)
        if startswith(l, "COMPONENTS"); sec = "C"; continue; elseif startswith(l, "NETS"); sec = "N"; continue; elseif startswith(l, "END ") || startswith(l, "SPECIALNETS") || startswith(l, "PINS"); sec = ""; continue; end
        s = lstrip(l)
        if sec == "C" && startswith(s, "- "); x = split(s); comp[x[2]] = x[3]
        elseif sec == "N"
            startswith(s, "- ") && (net = String(split(s)[2]); body = true; nid[net] = length(nid))
            i = findfirst("+ ", s); h = body ? (i === nothing ? s : s[1:first(i)-1]) : ""; i === nothing || (body = false)
            for m in eachmatch(r"\( (\S+) (\S+) \)", h); m[1] == "PIN" ? push!(ports, (m[2], net)) : push!(get!(con, m[1], Tuple{String,String}[]), (m[2], net)); end
        end
    end
    F = functions(Set(values(comp))); io = IOBuffer(); one = top == "tpu_tile"; n(x) = one ? "n$(nid[x])" : "n[$(nid[x])]"; ins = 0; ff = 0; outs = ("tx", "err", "busy", "tx[0]", "tx[1]", "tx[2]", "tx[3]"); bus = top == "tpu_tile"
    println(io, "module $top(input wire clk, input wire rst_n, ", bus ? "input wire [2:0] me, input wire [3:0] rx, output wire [3:0] tx, output wire busy, " : "input wire rx, output wire tx, ", "output wire err);\n", one ? join((" wire n$k;" for k in 0:length(nid)-1), "\n") : " wire [$(length(nid)-1):0] n /*verilator split_var*/;")   # single wires for iverilog, which is slow on one huge bus
    for (p, x) in ports; println(io, p in outs ? " assign $p = $(n(x));" : " assign $(n(x)) = $p;"); end
    lg = sort!([i for (i, c) in comp if haskey(con, i) && !occursin(r"dfrtp|diode|buf|dly|inv", c)]); victim = break_ == 0 ? "" : lg[(2break_ - 1) * length(lg) ÷ 10]
    for (i, c) in sort!(collect(comp)); haskey(con, i) || continue; t = Dict(con[i]); k = replace(c, P0 => "")
        if startswith(k, "dfrtp"); println(io, " reg r$ff; always @(posedge $(n(t["CLK"])) or negedge $(n(t["RESET_B"]))) if (!$(n(t["RESET_B"]))) r$ff <= 0; else r$ff <= $(n(t["D"])); assign $(n(t["Q"])) = r$ff;"); ff += 1
        elseif startswith(k, "diode"); continue
        else
            for (o, f) in F[c]; haskey(t, o) || continue
                e = replace(replace(f, "!" => "~"), r"[A-Za-z_][A-Za-z0-9_]*" => p -> haskey(t, p) ? n(t[p]) : error("$i $c pin $p open"))
                i == victim && (e = "~($e)")
                println(io, " assign $(n(t[o])) = $e;"); end
        end; ins += 1; end
    println(io, "endmodule"); (String(take!(io)), (gates = ins, flipflops = ff, nets = length(nid)))
end
if abspath(PROGRAM_FILE) == @__FILE__
blk = ARGS[1]; O = joinpath(homedir(), "OSS_DOWNLOADS", "juliaxls_experiments", "epic_chip"); top = blk == "tpu" ? "tpu_tile" : "epic_tile_$blk"; def = joinpath(O, "final_$blk", top * "_final.def"); W = mkpath(joinpath(O, "rtl", "gate_$blk")); ok = true
jobs = length(ARGS) > 1 ? [(k, (20, 110, 0)) for k in 1:5] : [(0, (20, 110, 0)), (0, (60, 20, 17))]                       # second argument "controls": five netlists with one gate inverted each
rs = Vector{Any}(undef, length(jobs)); info = nothing
for k in unique(first.(jobs)); v, s = netlist(def, top; break_ = k); global info = s; write(joinpath(mkpath(joinpath(W, "n$k")), "$top.v"), v); end
@sync for (i, (k, c)) in enumerate(jobs); Threads.@spawn rs[i] = blk == "tpu" ? Base.structdiff(tile_run(joinpath(W, "n$k"), "electronic", joinpath(W, "gate_$(k)_$i"); seed = i, n = length(ARGS) > 1 ? 120 : 40), (got = 0, want = 0)) : runtile(blk, joinpath(W, "n$k", "$top.v"), joinpath(W, "gate_$(blk)_$(k)_$i"); rise = c[1], fall = c[2], phase = c[3]); end
println("$top as laid out: ", info); for ((k, _), r) in zip(jobs, rs); println(k == 0 ? "case: " : "control $k, one gate inverted: ", r.ok ? "PASS " : "FAIL ", r); end
killed = count(r -> !r.ok, rs); length(ARGS) > 1 && println("controls caught: $killed of 5")
exit((length(ARGS) > 1 ? killed >= 4 : killed == 0) ? 0 : 1)
end
