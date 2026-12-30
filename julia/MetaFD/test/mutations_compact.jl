# Mutations of src/compact.jl, killed by test/t_compact.jl (and the solvers that use the operators).
push!(MUTATIONS, ("compact4 alpha 1/22 -> 1/20", "../MetaFDCore/src/compact.jl",
    ":compact4 => StaggeredScheme(:compact4, 1 / 22, 12 / 11, 0.0, 4)",
    ":compact4 => StaggeredScheme(:compact4, 1 / 20, 12 / 11, 0.0, 4)", ["compact"]))
push!(MUTATIONS, ("p4 alpha 1/10 -> 1/12", "../MetaFDCore/src/compact.jl",
    ":p4 => CollocatedScheme2(:p4, 1 / 10, 6 / 5, 0.0, 4)",
    ":p4 => CollocatedScheme2(:p4, 1 / 12, 6 / 5, 0.0, 4)", ["compact"]))
push!(MUTATIONS, ("cyclic Sherman-Morrison corner sign", "../MetaFDCore/src/compact.jl",
    "d[1] -= γ; d[n] -= α * α / γ", "d[1] -= γ; d[n] += α * α / γ", ["compact"]))
push!(MUTATIONS, ("staggered bwd wide stencil off by one", "../MetaFDCore/src/compact.jl",
    "s.b / 3 * (f[P(i+1)] - f[P(i-2)])", "s.b / 3 * (f[P(i+1)] - f[P(i-1)])", ["compact"]))
push!(MUTATIONS, ("modified wavenumber drops 1/3 on b", "../MetaFDCore/src/compact.jl",
    "(2s.b / 3) * sin(3θ / 2)", "(2s.b) * sin(3θ / 2)", ["compact"]))
