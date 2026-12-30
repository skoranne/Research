# Mutations of src/materials.jl, killed by test/t_materials.jl (the ADE-side ones also by t_nl1d.jl).
push!(MUTATIONS, ("materials Pole2 damping sign (gain)", "../MetaFDCore/src/materials.jl",
    "(p.b0 - im * ω * p.b1 - ω^2)", "(p.b0 + im * ω * p.b1 - ω^2)", ["materials"]))
push!(MUTATIONS, ("materials critical point a1 sign", "../MetaFDCore/src/materials.jl",
    "-2A * Ω * sin(φ), Ω^2 + Γ^2, 2Γ)", "2A * Ω * sin(φ), Ω^2 + Γ^2, 2Γ)", ["materials"]))
push!(MUTATIONS, ("materials chi3_norm 4/3 -> 1", "../MetaFDCore/src/materials.jl",
    "4 * n^2 * EPS0 * C0 * n2 / 3", "4 * n^2 * EPS0 * C0 * n2 / 4", ["materials"]))
push!(MUTATIONS, ("materials LiNbO3 pole frequency 1/sqrt(C) -> 1/C", "../MetaFDCore/src/materials.jl",
    "lorentz(B, 2π * (u.a / 1e-6) / sqrt(C))", "lorentz(B, 2π * (u.a / 1e-6) / C)", ["materials"]))
push!(MUTATIONS, ("materials Gaussian FWHM constant", "../MetaFDCore/src/materials.jl",
    "T = fwhm_fs / tu / sqrt(2 * log(2))", "T = fwhm_fs / tu / sqrt(log(2))", ["materials"]))
