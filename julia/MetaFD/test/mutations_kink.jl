# Mutations of src/kink.jl, killed by test/t_kink.jl.
push!(MUTATIONS, ("kink corrected cq b/2 -> b", "src/kink.jl",
    "RescaledKink(s, b, b / 2, 0.0, b, true, :corrected)", "RescaledKink(s, b, b, 0.0, b, true, :corrected)", ["kink"]))
push!(MUTATIONS, ("kink LP fold 3cq^2/4 -> 3cq^2/2", "src/kink.jl",
    "1 / sqrt(k.s - 3k.cq^2 / 4)", "1 / sqrt(k.s - 3k.cq^2 / 2)", ["kink"]))
push!(MUTATIONS, ("kink numerator drops factor 2 on E v^2 W^2", "src/kink.jl",
    "numer(k::RescaledKink, E, W, v) = 2E * v^2 * W^2", "numer(k::RescaledKink, E, W, v) = E * v^2 * W^2", ["kink"]))
push!(MUTATIONS, ("kink Case I pole eps_inf -> eps_s", "src/kink.jl",
    "(p.eps_inf * v^2 - p.c^2)", "(p.eps_s * v^2 - p.c^2)", ["kink"]))
