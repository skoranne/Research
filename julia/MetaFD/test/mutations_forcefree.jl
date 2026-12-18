# Mutations of src/forcefree.jl that t_forcefree.jl must kill.
push!(MUTATIONS, ("forcefree: Yoshida-4 weight uses 2^(1/2)", "src/forcefree.jl",
                  "w1 = 1 / (2 - 2^(1 / 3))", "w1 = 1 / (2 - 2^(1 / 2))", ["forcefree"]))
push!(MUTATIONS, ("forcefree: Verlet drift step halved", "src/forcefree.jl",
                  "        @. q += a * p", "        @. q += (a / 2) * p", ["forcefree"]))
push!(MUTATIONS, ("forcefree: SympNet linear shear not symmetrised (not symplectic)", "src/forcefree.jl",
                  "S = (l.S .+ l.S') ./ 2", "S = l.S", ["forcefree"]))
push!(MUTATIONS, ("forcefree: Langevin noise amplitude sqrt(1-c) instead of sqrt(1-c²)", "src/forcefree.jl",
                  "fill(sqrt(th.kT * (1 - c^2)), 1, 1)", "fill(sqrt(th.kT * (1 - c)), 1, 1)", ["forcefree"]))
push!(MUTATIONS, ("forcefree: LJ force prefactor 24 -> 48", "src/forcefree.jl",
                  "f = 24 * ir2 * ir6 * (2ir6 - 1)", "f = 48 * ir2 * ir6 * (2ir6 - 1)", ["forcefree"]))
