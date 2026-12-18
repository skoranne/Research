# Mutations of src/vacuumqed.jl and src/vacuumcell.jl that t_vacuum.jl must kill.
push!(MUTATIONS, ("vacuum: PMC r_p sign (Boyer becomes Brown–Maclay)", "src/vacuumqed.jl",
                  "m2 isa PMC && return (1.0, -1.0), Inf, 0.0", "m2 isa PMC && return (1.0, 1.0), Inf, 0.0", ["vacuum"]))
push!(MUTATIONS, ("vacuum: energy density loses the 1/2", "src/vacuumqed.jl",
                  "ρ = (tr(EE) + tr(BB)) / 2", "ρ = (tr(EE) + tr(BB))", ["vacuum"]))
push!(MUTATIONS, ("vacuum: round-trip pressure 2κ -> κ", "src/vacuumqed.jl",
                  "-2κ * real(tr((I - M) \\ M)))", "-κ * real(tr((I - M) \\ M)))", ["vacuum"]))
push!(MUTATIONS, ("vacuum: Matsubara n = 0 weight 1/2 dropped (pressure)", "src/vacuumqed.jl",
                  "        for n in 0:ceil(Int, 40 / (2a * ξ1)) + 2\n            ξ = n == 0 ? 1e-9 * ξ1 : n * ξ1; fac = n == 0 ? 0.5 : 1.0",
                  "        for n in 0:ceil(Int, 40 / (2a * ξ1)) + 2\n            ξ = n == 0 ? 1e-9 * ξ1 : n * ξ1; fac = 1.0", ["vacuum"]))
push!(MUTATIONS, ("vacuum: VacuumCell Fresnel r_TM wrong (ε on the wrong κ)", "src/vacuumcell.jl",
                  "rTM1, rTM2 = (e1 * κ - k1) / (e1 * κ + k1), (e2 * κ - k2) / (e2 * κ + k2)",
                  "rTM1, rTM2 = (κ - e1 * k1) / (κ + e1 * k1), (κ - e2 * k2) / (κ + e2 * k2)", ["vacuum"]))
push!(MUTATIONS, ("vacuum: VacuumCell Drude real-axis damping sign (acausal Au)", "src/vacuumcell.jl",
                  "m.ωp != 0 && (e -= m.ωp^2 / (ω * (ω + im * m.γp)))", "m.ωp != 0 && (e -= m.ωp^2 / (ω * (ω - im * m.γp)))", ["vacuum"]))
