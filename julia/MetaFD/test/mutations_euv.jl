# Mutations of src/euv_fdtd.jl that t_euv.jl must kill.
push!(MUTATIONS, ("euv: TMM p admittance loses ε", "src/euv_fdtd.jl",
                  "pol === :s ? kz : ε * k0^2 / kz", "pol === :s ? kz : k0^2 / kz", ["euv"]))
push!(MUTATIONS, ("euv: r_p sign convention flipped", "src/euv_fdtd.jl",
                  "(rs = Γs * inc.Es, rp = -Γp * inc.Ep)", "(rs = Γs * inc.Es, rp = Γp * inc.Ep)", ["euv"]))
push!(MUTATIONS, ("euv: Crank–Nicolson conductivity doubled in the E update", "src/euv_fdtd.jl",
                  "e = εc[c]; σ = imag.(e) .* Ω ./ cfac; ei = real.(e)\n        todev(backend, T, (ei .- σ .* dt ./ 2)",
                  "e = εc[c]; σ = 2 .* imag.(e) .* Ω ./ cfac; ei = real.(e)\n        todev(backend, T, (ei .- σ .* dt ./ 2)", ["euv"]))
push!(MUTATIONS, ("euv: frequency pre-warp dropped", "src/euv_fdtd.jl",
                  "dt = 2 * sin(π / Nper) / w0", "dt = 2π / (Nper * w0)", ["euv"]))
