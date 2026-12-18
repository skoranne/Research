# Mutations of src/cloak.jl for test/mutation.jl (each must be KILLED by test/t_cloak.jl).
push!(MUTATIONS, ("cloak: outgoing wave is H² (wrong Hankel kind)", "src/cloak.jl",
                  "    besselj_seq(nmax, z) .+ im .* bessely_seq(nmax, z)\nend", "    besselj_seq(nmax, z) .- im .* bessely_seq(nmax, z)\nend", ["cloak"]))
push!(MUTATIONS, ("cloak: σ_sca drops the ±n factor 2", "src/cloak.jl",
                  "ss = abs2(c[1]) + 2 * sum(abs2, @view c[2:end]; init = 0.0)", "ss = abs2(c[1]) + sum(abs2, @view c[2:end]; init = 0.0)", ["cloak"]))
push!(MUTATIONS, ("cloak: TM shell cancellation sign (ε_s + 1)", "src/cloak.jl",
                  "(εs - 1) * (εs + εc) / ((εs - εc) * (εs + 1)) : (εs - 1) / (εs - εc)",
                  "(εs - 1) * (εs + εc) / ((εs - εc) * (εs + 1)) : (εs + 1) / (εs - εc)", ["cloak"]))
push!(MUTATIONS, ("cloak: TE boundary weight 1/μ instead of 1/ε", "src/cloak.jl",
                  "push!(wl, pol === :TM ? 1 / ly.mu : 1 / ly.eps)", "push!(wl, 1 / ly.mu)", ["cloak"]))
push!(MUTATIONS, ("cloak: optical theorem sign", "src/cloak.jl", "ext = -4 / k * se", "ext = 4 / k * se", ["cloak"]))
push!(MUTATIONS, ("cloak: Miller normalisation e^{+iz} for Im z ≥ 0", "src/cloak.jl",
                  "f = (s == -im ? exp(-im * z) : exp(im * z)) / nrm", "f = (s == -im ? exp(im * z) : exp(-im * z)) / nrm", ["cloak"]))
push!(MUTATIONS, ("cloak: sphere magnetic modes use 1/ε", "src/cloak.jl",
                  "w = mode === :E ? [1 / ComplexF64(eps[l]) for l in 1:L] : [1 / ComplexF64(mu[l]) for l in 1:L]",
                  "w = [1 / ComplexF64(eps[l]) for l in 1:L]", ["cloak"]))
push!(MUTATIONS, ("cloak: reduced TO μ_r not squared", "src/cloak.jl",
                  "mur(r) = (ideal ? (r - R1) / r : ((r - R1) / r)^2) * lf", "mur(r) = (ideal ? (r - R1) / r : ((r - R1) / r)) * lf", ["cloak"]))
