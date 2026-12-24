# Faults put into the tile RTL on purpose; tile_check.jl has to fail on each.   julia -t 5 --project=$HOME/GITHUB/bsc_julia tile_mutations.jl RTLDIR
include(joinpath(@__DIR__, "tile_check.jl"))
const MUT = [("gdn", "wrong CRC accepted", r"__r_crc == 8'h00", "1'b1"), ("kaporin", "wrong CRC accepted", r"__r_crc == 8'h00", "1'b1"),
             ("gdn", "repeated tag computed again", r"(\w+ == __have_tag|__have_tag == \w+)", "1'b0"), ("kaporin", "bit sampled two clocks off", r"__r_ph == 2'h2", "__r_ph == 2'h0"),
             ("gdn", "bit sampled two clocks off", r"__r_ph == 2'h2", "__r_ph == 2'h0")]
dir = ARGS[1]; res = Vector{Any}(undef, length(MUT))
@sync for (i, (b, nm, re, to)) in enumerate(MUT); Threads.@spawn begin
    s = read(joinpath(dir, "epic_tile_$b.v"), String); n = length(collect(eachmatch(re, s))); w = mkpath(joinpath(dir, "mut_$i")); f = joinpath(w, "epic_tile_$b.v"); write(f, replace(s, re => to))
    res[i] = n == 0 ? "NOT APPLIED" : (r = [runtile(b, f, joinpath(w, "mut$(i)_c$j"); rise = c[1], fall = c[2], phase = 0) for (j, c) in enumerate(((20, 110), (60, 20)))]; any(x -> !x.ok, r) ? "killed ($n place(s); wrong answers $([x.bad for x in r]))" : "SURVIVED")
end; end
for (m, r) in zip(MUT, res); println(m[1], ": ", m[2], ": ", r); end
exit(all(startswith("killed"), res) ? 0 : 1)
