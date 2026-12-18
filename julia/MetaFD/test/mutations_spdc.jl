# Mutations of src/spdc.jl, killed by test/t_spdc.jl.
push!(MUTATIONS, ("spdc: chi = d (dropped factor 2)", "src/spdc.jl",
    "χ[lab[i], lab[j], lab[k]] = 2dc[i, j, k]", "χ[lab[i], lab[j], lab[k]] = dc[i, j, k]", ["spdc"]))
push!(MUTATIONS, ("spdc: rate per W instead of per mW", "src/spdc.jl",
    "(2π * C0 / (λs * 1e-6)^2) * 1e-9 * 1e-3", "(2π * C0 / (λs * 1e-6)^2) * 1e-9", ["spdc"]))
push!(MUTATIONS, ("spdc: Zelmon B2 digit swap", "src/spdc.jl",
    "(0.5981, 0.0666)", "(0.5918, 0.0666)", ["spdc"]))
push!(MUTATIONS, ("spdc: backward-wave phase reference", "src/spdc.jl",
    "Xm = cis.(m.q .* (k0 * (d - s))) .* sol.cm[l]", "Xm = cis.(m.q .* (k0 * s)) .* sol.cm[l]", ["spdc"]))
