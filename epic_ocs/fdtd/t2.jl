include("parts.jl")
h = parse(Float64, ARGS[2])
old12 = (W = 7.0, L = 30.0, yo = 2.5, wt = 1.0); old22 = (W = 8.0, L = 60.0, yo = 2.5, wt = 1.0)
d, y = Dict("n12" => (M12, [0.0]), "n22" => (M22, [1.6]), "o12" => (old12, [0.0]), "o22" => (old22, [2.5]))[ARGS[1]]
p, Lx, Ly = coupler(d; yin = y, yc = 6.5); ref, _, _ = coupler(d; yin = [0.0], yout = [0.0], yc = 6.5)
r = solve([p], Lx, Ly; h = h, passes = parse(Float64, ARGS[3])); P = r.P[1]
@printf("%s h %.3f: up %.4f down %.4f  sum %.4f  back %.5f phase %.1f settle %.1e  %.0f s\n", ARGS[1], h, P["out1"] / P["in1"], P["out2"] / P["in1"], (P["out1"] + P["out2"]) / P["in1"], r.B[1]["in1"] / P["in1"], rad2deg(angle(r.A[1]["out1"] / r.A[1]["out2"])), r.settled, r.secs)
