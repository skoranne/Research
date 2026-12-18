# Mutations of src/nlmaxwell1d.jl, killed by test/t_nl1d.jl.
push!(MUTATIONS, ("nl1d CN ADE q: dt^2 b0/4 -> /2", "src/nlmaxwell1d.jl",
    "q = 1 + dt * p.b1 / 2 + dt^2 * p.b0 / 4", "q = 1 + dt * p.b1 / 2 + dt^2 * p.b0 / 2", ["nl1d"]))
push!(MUTATIONS, ("nl1d chi2 sign in the pointwise constitutive law", "src/nlmaxwell1d.jl",
    "g = A * a + m.chi2 * a^2 + m.chi3 * a^3 - R", "g = A * a - m.chi2 * a^2 + m.chi3 * a^3 - R", ["nl1d"]))
push!(MUTATIONS, ("nl1d Kerr energy density 3/4 chi3 -> 1/2", "src/nlmaxwell1d.jl",
    "0.75m.chi3 * e^4", "0.5m.chi3 * e^4", ["nl1d"]))
push!(MUTATIONS, ("nl1d Debye CN drops the old field", "src/nlmaxwell1d.jl",
    "g * (Eo + a)", "g * (2a)", ["nl1d"]))
push!(MUTATIONS, ("nl1d open-boundary explicit bwd row off by one", "src/nlmaxwell1d.jl",
    "explb = [1, 2, N]", "explb = [1, N - 1, N]", ["nl1d"]))
push!(MUTATIONS, ("nl1d CPML H profile on integer nodes", "src/nlmaxwell1d.jl",
    "cpml_profile(N, npml, h, dt; half = true)", "cpml_profile(N, npml, h, dt; half = false)", ["nl1d"]))
push!(MUTATIONS, ("nl1d soft source missing dt", "src/nlmaxwell1d.jl",
    "st.D[i] += dt * src[2]", "st.D[i] += src[2]", ["nl1d"]))
