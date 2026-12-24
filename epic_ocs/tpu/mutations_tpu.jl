# Planted faults in the kernels of the TPU tile: every one has to make tile_test.jl fail.   julia mutations_tpu.jl RTLDIR     (rebuilds the tile per fault, a few at a time)
const MUT = [("mul product exponent", "prod_e(mp, ep) = mp >= 32768 ? ep + 1 : ep", "prod_e(mp, ep) = ep"), ("alignment uses the wrong shift", "sh4(x, d) = (d & 4) == 4 ? (x >> 4) : x", "sh4(x, d) = (d & 4) == 4 ? (x >> 3) : x"),
    ("ties not to even", "((m & 65535) == 32768 && ((m >> 16) & 1) == 1)", "(m & 65535) == 32768"), ("softmax constant", "(d * 1477) >> 10", "(d * 1476) >> 10"), ("correction flips nothing", "xor2(a, b) = a ⊻ b", "xor2(a, b) = a"), ("quotient rounding", "((x & 511) == 256 && ((x >> 9) & 1) == 1)", "false")]
const R = abspath(ARGS[1]); const B = "--project=" * joinpath(homedir(), "GITHUB", "bsc_julia"); res = Vector{String}(undef, length(MUT))
Base.Experimental.@sync for (i, (n, a, b)) in enumerate(MUT); @async begin
    d = joinpath(R, "mut_$i"); rm(d; recursive = true, force = true); mkpath(d); for f in ("tpu_kernels.jl", "tpu_tables.jl", "tpu_code.jl", "tpu_rtl.jl"); cp(joinpath(@__DIR__, f), joinpath(d, f)); end
    s = read(joinpath(d, "tpu_kernels.jl"), String); occursin(a, s) || error("fault $n does not apply"); write(joinpath(d, "tpu_kernels.jl"), replace(s, a => b)); run(pipeline(`$(Base.julia_cmd()) $B $(joinpath(d, "tpu_rtl.jl")) $d electronic`; stdout = devnull, stderr = devnull))
    o = read(ignorestatus(`$(Base.julia_cmd()) $(joinpath(@__DIR__, "tile_test.jl")) $d electronic`), String); res[i] = (occursin("FAIL", o) ? "caught   " : "MISSED   ") * n end; end
foreach(println, res); exit(all(startswith("caught"), res) ? 0 : 1)
