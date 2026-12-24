# The optical tile with its FDTD table at less and less light: when do answers stop being bit exact?   julia optical_noise.jl RTLDIR    -> stdout
include("tile_test.jl"); T = readlines(joinpath(@__DIR__, "..", "out", "fdtd", "optical_table.txt")); println("noise of a 4 x 4 bit product in units (full scale 225) -> packets wrong or lost, of those that need an answer")
L = [parse(Float64, T[1]), 0.1, 0.2, 1.0]; R = Vector{Any}(undef, length(L)); Threads.@threads for i in eachindex(L); R[i] = tile_run(ARGS[1], "optical", joinpath(ARGS[1], "noise_$i"); seed = 5, n = 60, table = string(L[i], "\n", join(T[2:end], "\n"), "\n")); end
for (l, r) in zip(L, R); println("  ", round(l, digits = 3), "  answers $(r.answers) of $(r.expected), wrong $(r.wrong)"); end
