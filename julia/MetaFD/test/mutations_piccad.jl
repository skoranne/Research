# Mutations of src/pic_cad.jl, killed by test/t_piccad.jl.
push!(MUTATIONS, ("piccad: spline second-derivative system 4 -> 2", "src/pic_cad.jl",
    "a = fill(1.0, n - 2); b = fill(4.0, n - 2); c = fill(1.0, n - 2)", "a = fill(1.0, n - 2); b = fill(2.0, n - 2); c = fill(1.0, n - 2)", ["piccad"]))
push!(MUTATIONS, ("piccad: cosine taper without the 1/2", "src/pic_cad.jl",
    "w0 + (wc - w0) * (1 - cos(π * clamp(s, 0.0, Lt) / Lt)) / 2", "w0 + (wc - w0) * (1 - cos(π * clamp(s, 0.0, Lt) / Lt))", ["piccad"]))
push!(MUTATIONS, ("piccad: heat faces use the arithmetic mean", "src/pic_cad.jl",
    "ky = [2k[i, j] * k[i, j+1] / (k[i, j] + k[i, j+1]) for i in 1:nx, j in 1:ny-1]", "ky = [(k[i, j] + k[i, j+1]) for i in 1:nx, j in 1:ny-1]", ["piccad"]))
push!(MUTATIONS, ("piccad: heat stencil drops one face", "src/pic_cad.jl",
    "ky[i, j-1] * (u[i, j] - u[i, j-1]) + ky[i, j] * (u[i, j] - u[i, j+1])", "ky[i, j-1] * (u[i, j] - u[i, j-1])", ["piccad"]))
push!(MUTATIONS, ("piccad: MMI two-image length 3/8 -> 3/4", "src/pic_cad.jl", "    3Lpi / 8\n", "    3Lpi / 4\n", ["piccad"]))
push!(MUTATIONS, ("piccad: thermal shift divided by n_eff instead of n_g", "src/pic_cad.jl",
    "lam * dn * dT / ng, ng, dn", "lam * dn * dT / ne(lam), ng, dn", ["piccad"]))
push!(MUTATIONS, ("piccad: Y arms not mirrored", "src/pic_cad.jl",
    "abs(u - c) <= wg / 2 * f", "abs(x - xc - c) <= wg / 2 * f", ["piccad"]))
push!(MUTATIONS, ("piccad: parabola vertex sign", "src/pic_cad.jl",
    "x[i] - (x[i+1] - x[i-1]) / 2 * (d1 + d2) / (2 * (d2 - d1))", "x[i] + (x[i+1] - x[i-1]) / 2 * (d1 + d2) / (2 * (d2 - d1))", ["piccad"]))
