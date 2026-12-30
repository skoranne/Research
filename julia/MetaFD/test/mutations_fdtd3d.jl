# Mutations of src/fdtd3d.jl for test/mutation.jl (each must be KILLED by test/t_fdtd3d.jl).
push!(MUTATIONS, ("fdtd3d: wide-stencil coefficient b/3 -> b/2 (exp4/compact6)", "../MetaFDCore/src/fdtd3d.jl",
                  "b = fill(s.b / 3 / h, n)", "b = fill(s.b / 2 / h, n)", ["fdtd3d"]))
push!(MUTATIONS, ("fdtd3d: energy-Kerr correction loses its 1/2", "../MetaFDCore/src/fdtd3d.jl",
                  "w = chi3 / 2 * (dx * dx + dy * dy + dz * dz)", "w = chi3 * (dx * dx + dy * dy + dz * dz)", ["fdtd3d"]))
push!(MUTATIONS, ("fdtd3d: 3m χ2 tensor, sign of -c22 Ex² in Py", "../MetaFDCore/src/fdtd3d.jl",
                  "my = -c22 * ax * ax + c22 * ay * ay", "my = c22 * ax * ax + c22 * ay * ay", ["fdtd3d"]))
push!(MUTATIONS, ("fdtd3d: CN pole gain dt*a0/2 -> dt*a0", "../MetaFDCore/src/fdtd3d.jl",
                  "jk = (dt * a0 / 2 + a1) / q", "jk = (dt * a0 + a1) / q", ["fdtd3d"]))
push!(MUTATIONS, ("fdtd3d: int4 transpose interpolation off by one (not the adjoint)", "../MetaFDCore/src/fdtd3d.jl",
                  "(sh3(M, i, j, k, ax, 2, n, per) + sh3(M, i, j, k, ax, -1, n, per))",
                  "(sh3(M, i, j, k, ax, 2, n, per) + sh3(M, i, j, k, ax, -2, n, per))", ["fdtd3d"]))
