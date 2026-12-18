# Mutations of src/rcwa.jl, killed by test/t_rcwa.jl (and t_spdc.jl, whose RCWA copy is the same file).
push!(MUTATIONS, ("rcwa: stack phase drops factor 2", "src/rcwa.jl",
    "ph = cis(2 * q * st.d[j])", "ph = cis(q * st.d[j])", ["rcwa"]))
push!(MUTATIONS, ("rcwa: toeplitz index transposed in x", "src/rcwa.jl",
    "C[i, j] = T[G[i, 1] - G[j, 1] + Dm + 1, G[i, 2] - G[j, 2] + Dn + 1]",
    "C[i, j] = T[G[j, 1] - G[i, 1] + Dm + 1, G[i, 2] - G[j, 2] + Dn + 1]", ["rcwa"]))
push!(MUTATIONS, ("rcwa: 1D conical coupling sign", "src/rcwa.jl",
    "Z = .-C ./ (F2.values .- transpose(F1.values))", "Z = C ./ (F2.values .- transpose(F1.values))", ["rcwa"]))
push!(MUTATIONS, ("rcwa: rectangle Fourier coefficient sign", "src/rcwa.jl",
    "/ (-2im * π * m)", "/ (2im * π * m)", ["rcwa"]))
