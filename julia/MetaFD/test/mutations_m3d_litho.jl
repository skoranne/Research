# Mutations of src/m3d_litho.jl that test/t_m3d_litho.jl must kill!
push!(MUTATIONS, ("m3d: transmitted Ez transversality sign flipped", "src/m3d_litho.jl",
    "ezt = +(kx[i] * ext + ky[i] * eyt) / kzs",
    "ezt = -(kx[i] * ext + ky[i] * eyt) / kzs", ["m3d_litho"]))
push!(MUTATIONS, ("m3d: Redheffer star drops multiple-reflection feedback", "src/m3d_litho.jl",
    "F1 = lu(Id - B11 * A22)",
    "F1 = lu(Id)", ["m3d_litho"]))
push!(MUTATIONS, ("m3d: Alt-PSM etch depth drops factor 2", "src/m3d_litho.jl",
    "d_etch = λ / (2.0 * (real(N_QZ_193) - 1.0))",
    "d_etch = λ / (real(N_QZ_193) - 1.0)", ["m3d_litho"]))
push!(MUTATIONS, ("m3d: Berreman drops uniaxial off-diagonal anisotropy", "src/m3d_litho.jl",
    "Matrix{ComplexF64}(eo * I, 3, 3) + (ee - eo) * (c * transpose(c))",
    "Matrix{ComplexF64}(eo * I, 3, 3)", ["m3d_litho"]))
push!(MUTATIONS, ("m3d: Berreman Δ[1,4] drops px^2/ezz TM coupling", "src/m3d_litho.jl",
    "Δ[1, 4] =  1.0 - px^2 / ezz",
    "Δ[1, 4] =  1.0", ["m3d_litho"]))
push!(MUTATIONS, ("m3d: Névot–Croce drops factor 2 in roughness attenuation", "src/m3d_litho.jl",
    "r0 * exp(-2.0 * q1 * q2 * sigma_nm^2)",
    "r0 * exp(-q1 * q2 * sigma_nm^2)", ["m3d_litho"]))
push!(MUTATIONS, ("m3d: Rayleigh–Rice TIS drops factor 4π -> 2π", "src/m3d_litho.jl",
    "arg = (4π * sigma_msfr_nm * cosd(theta_deg) / λ)^2",
    "arg = (2π * sigma_msfr_nm * cosd(theta_deg) / λ)^2", ["m3d_litho"]))
push!(MUTATIONS, ("m3d: shadowing asymmetry sign flipped", "src/m3d_litho.jl",
    "amp_asym = (abs(ap) - abs(am)) / max(abs(ap) + abs(am), 1e-30)",
    "amp_asym = (abs(am) - abs(ap)) / max(abs(ap) + abs(am), 1e-30)", ["m3d_litho"]))
