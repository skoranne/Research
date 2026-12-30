# Mutations of src/mie3d.jl and new 3D heterogeneous/dissipation/green features in src/fdtd3d.jl,
# killed by test/t_mie3d.jl.
push!(MUTATIONS, ("mie3d: Bohren-Huffman TM coefficient ta uses m*Dn instead of Dn/m", "src/mie3d.jl",
                  "ta = Dn / m + n / x", "ta = m * Dn + n / x", ["mie3d"]))
push!(MUTATIONS, ("mie3d: Airy slab reflection flips interference sign", "src/mie3d.jl",
                  "r = (r12 + r23 * e2) / den", "r = (r12 - r23 * e2) / den", ["mie3d"]))
push!(MUTATIONS, ("mie3d: 3D FluxBox absorption cross-section sign flipped", "src/mie3d.jl",
                  "σa[f] = -0.5 * h2 * Pt / I0", "σa[f] = 0.5 * h2 * Pt / I0", ["mie3d"]))
push!(MUTATIONS, ("mie3d: subpixel3d Kottke tensor uses arithmetic mix instead of inverse-eps harmonic mix", "../MetaFDCore/src/fdtd3d.jl",
                  "arr[i, j, k] = 1 / (na2 / ha + (1 - na2) / ar)", "arr[i, j, k] = na2 * ha + (1 - na2) * ar", ["mie3d"]))
push!(MUTATIONS, ("mie3d: CN-ADE Lorentz dissipation drops factor 2", "../MetaFDCore/src/fdtd3d.jl",
                  "c = dt * b1 / a0", "c = dt * b1 / (2 * a0)", ["mie3d"]))
push!(MUTATIONS, ("mie3d: compact4 green backward stencil breaks skew-adjointness", "../MetaFDCore/src/fdtd3d.jl",
                  "cb = [-cf[nc + 1 - t] for t in 1:nc]", "cb = [cf[nc + 1 - t] for t in 1:nc]", ["mie3d"]))
