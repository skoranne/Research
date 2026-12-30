# Mutations of the add-on src/subgrid1d.jl, killed by test/t_subgrid.jl.
push!(MUTATIONS, ("subgrid Pade row sum loses the right off-diagonal", "../MetaFDCore/src/subgrid1d.jl",
    "d = [a - (i > 1 ? e[i-1] : 0.0) - (i < N ? e[i] : 0.0) for i in 1:N]",
    "d = [a - (i > 1 ? e[i-1] : 0.0) for i in 1:N]", ["subgrid"]))
push!(MUTATIONS, ("subgrid left end mass weight 1/2 -> 1", "../MetaFDCore/src/subgrid1d.jl",
    "w = ones(N + 1); w[1] = 0.5; w[end] = 0.5", "w = ones(N + 1); w[1] = 1.0; w[end] = 0.5", ["subgrid"]))
push!(MUTATIONS, ("subgrid interface constraint drops the 1/2", "../MetaFDCore/src/subgrid1d.jl",
    "K = [dt/(2L.mE[end])-G[1, 1]  -G[1, 2];", "K = [dt/(L.mE[end])-G[1, 1]  -G[1, 2];", ["subgrid"]))
push!(MUTATIONS, ("subgrid fine-block time average uses the end value only", "../MetaFDCore/src/subgrid1d.jl",
    "aL += (eL + F.E[1]) / 2", "aL += F.E[1]", ["subgrid"]))
push!(MUTATIONS, ("subgrid interface trace sign", "../MetaFDCore/src/subgrid1d.jl",
    "b.r[1] -= λL; b.r[end] += λR", "b.r[1] += λL; b.r[end] += λR", ["subgrid"]))
