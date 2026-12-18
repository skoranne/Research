# Mutations of src/fdtd2d.jl and the TE add-on src/fdtd2d_te.jl, killed by test/t_fdtd2d.jl.
push!(MUTATIONS, ("fdtd2d TM Hx update sign", "src/fdtd2d.jl",
    "Hx[i, j, k] -= dt * dy", "Hx[i, j, k] += dt * dy", ["fdtd2d"]))
push!(MUTATIONS, ("fdtd2d cyclic Sherman-Morrison weight in tri_y", "src/fdtd2d.jl",
    "s = (d[i, 1, k] + vn * d[i, n, k]) / den", "s = (d[i, 1, k] - vn * d[i, n, k]) / den", ["fdtd2d"]))
push!(MUTATIONS, ("fdtd2d open-boundary bwd explicit rows off by one", "src/fdtd2d.jl",
    "expl = fwd ? [1, n - 1, n] : [1, 2, n]", "expl = fwd ? [1, n - 1, n] : [1, n - 1, n]", ["fdtd2d"]))
push!(MUTATIONS, ("fdtd2d TE CN branch drops the ADE E-coupling", "src/fdtd2d_te.jl",
    "en = (Dt - csum) / (einf + ksum)", "en = (Dt - csum) / einf", ["fdtd2d"]))
push!(MUTATIONS, ("fdtd2d TE scattered field adds the incident field", "src/fdtd2d_te.jl",
    "E[i, j, k] = En - T(einc)", "E[i, j, k] = En + T(einc)", ["fdtd2d"]))
