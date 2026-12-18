# Mutations of src/nlse.jl for test/mutation.jl (each must be KILLED by test/t_nlse.jl).
push!(MUTATIONS, ("nlse: Ω sign convention flipped (wrong chirp / dispersion sign)", "src/nlse.jl",
                  "-2π .* collect(fftfreq(N, 1 / dt))", "2π .* collect(fftfreq(N, 1 / dt))", ["nlse"]))
push!(MUTATIONS, ("nlse: RK4IP final weight k3/3 -> k3/6", "src/nlse.jl",
                  "A .= AI .+ k1 ./ 6 .+ k2 ./ 3 .+ k3 ./ 3", "A .= AI .+ k1 ./ 6 .+ k2 ./ 3 .+ k3 ./ 6", ["nlse"]))
push!(MUTATIONS, ("nlse: exact SPM rotation picks up a factor 2", "src/nlse.jl",
                  "p.A .*= cis.(γh .* abs2.(p.A))", "p.A .*= cis.(2 .* γh .* abs2.(p.A))", ["nlse"]))
push!(MUTATIONS, ("nlse: SHG coupling Γ loses its factor 2", "src/nlse.jl",
                  "shg_gamma(λ1um, n1, n2, d_eff) = 2 *", "shg_gamma(λ1um, n1, n2, d_eff) = 1 *", ["nlse"]))
push!(MUTATIONS, ("nlse: self-steepening ∂_T sign flipped", "src/nlse.jl",
                  "p.w .*= (-im) .* m.Ωd", "p.w .*= (im) .* m.Ωd", ["nlse"]))
