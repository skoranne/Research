# Mutations of src/hetero_pic.jl, killed by test/t_heteropic.jl.
push!(MUTATIONS, ("heteropic: TE x-face 1/ε not the arithmetic-ε mean", "src/hetero_pic.jl",
    "ap = 2 / (e + ep); am = 2 / (e + em)", "ap = 1 / e; am = 1 / e", ["heteropic"]))
push!(MUTATIONS, ("heteropic: Li Si Sellmeier digit swap", "src/hetero_pic.jl",
    "11.6858 + 0.939816", "11.6885 + 0.939816", ["heteropic"]))
push!(MUTATIONS, ("heteropic: push-pull Vπ·L drops the factor 2", "src/hetero_pic.jl",
    "(2 * ne^3 * r33 * Γ) * 100", "(ne^3 * r33 * Γ) * 100", ["heteropic"]))
push!(MUTATIONS, ("heteropic: electrode loss dB -> Np uses 10/ln10", "src/hetero_pic.jl",
    "a = α0 * sqrt(f_GHz) * L_cm / (20 / log(10))", "a = α0 * sqrt(f_GHz) * L_cm / (10 / log(10))", ["heteropic"]))
push!(MUTATIONS, ("heteropic: SHG CMT FF phase-mismatch sign", "src/hetero_pic.jl",
    "rhs(z, a) = (im * κ * a[2] * conj(a[1]) * cis(-Δk * z), im * κ * a[1]^2 * cis(Δk * z))",
    "rhs(z, a) = (im * κ * a[2] * conj(a[1]) * cis(Δk * z), im * κ * a[1]^2 * cis(Δk * z))", ["heteropic"]))
push!(MUTATIONS, ("heteropic: non-SVEA Green term uses K − k2", "src/hetero_pic.jl",
    "(2kSH * (Kd + kSH))", "(2kSH * (Kd - kSH))", ["heteropic"]))
push!(MUTATIONS, ("heteropic: conductor face uses the harmonic mean", "src/hetero_pic.jl",
    "w = (free[ii, jj] ? hm(e[i, j], e[ii, jj]) : e[i, j]) / hh^2", "w = hm(e[i, j], e[ii, jj]) / hh^2", ["heteropic"]))
push!(MUTATIONS, ("heteropic: Marcuse 1.619 -> 1.916", "src/hetero_pic.jl",
    "0.65 + 1.619 / V^1.5", "0.65 + 1.916 / V^1.5", ["heteropic"]))
push!(MUTATIONS, ("heteropic: FCA carrier density loses the 2 in 2hν", "src/hetero_pic.jl",
    "(βtpa * τ * P^2 / (2hν * aeff^2))", "(βtpa * τ * P^2 / (hν * aeff^2))", ["heteropic"]))
push!(MUTATIONS, ("heteropic: EME step phase doubled", "src/hetero_pic.jl",
    "b = O * (cis.(k0 .* real.(nold) .* dy) .* b)", "b = O * (cis.(k0 .* real.(nold) .* 2dy) .* b)", ["heteropic"]))
push!(MUTATIONS, ("heteropic: TM slab ρ uses n/ncore", "src/hetero_pic.jl",
    "ρs = pol === :TE ? 1.0 : (ncore / nsub)^2", "ρs = pol === :TE ? 1.0 : (nsub / ncore)^2", ["heteropic"]))
push!(MUTATIONS, ("heteropic: η0 missing the 8 in 8π²", "src/hetero_pic.jl",
    "shg_eta0(λf, n1, n2, inv_a; d = D33) = 8π^2 * d^2", "shg_eta0(λf, n1, n2, inv_a; d = D33) = π^2 * d^2", ["heteropic"]))
