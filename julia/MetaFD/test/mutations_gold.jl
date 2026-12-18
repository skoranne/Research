# Mutations of src/gold.jl for test/mutation.jl (each must be KILLED by test/t_gold.jl).
push!(MUTATIONS, ("gold: critical-point anti-resonant term phase sign", "src/gold.jl",
                  "cis(-φ) / (W + ω + im * G)", "cis(φ) / (W + ω + im * G)", ["gold"]))
push!(MUTATIONS, ("gold: TE Mie coefficient uses the TM contrast placement", "src/gold.jl",
                  "an(n) = (m * besselj(n, mx) * dJ(n, x) - besselj(n, x) * dJ(n, mx)) /",
                  "an(n) = (besselj(n, mx) * dJ(n, x) - m * besselj(n, x) * dJ(n, mx)) /", ["gold"]))
push!(MUTATIONS, ("gold: TE Mie series drops the ±n factor 2", "src/gold.jl",
                  "v = an(n); se += 2v", "v = an(n); se += v", ["gold"]))
push!(MUTATIONS, ("gold: eV -> normalised frequency loses 2π (wrong unit)", "src/gold.jl",
                  "const EV2W = 2π / HC_EVUM", "const EV2W = 1 / HC_EVUM", ["gold"]))
