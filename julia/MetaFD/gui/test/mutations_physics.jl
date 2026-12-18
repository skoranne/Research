# Physics and algorithm mutations (see mutation.jl). Each must be killed by the named test files.
append!(MUTATIONS, [
    ("Ralph CZ beam splitter 1/3 -> 0.3", "gui/server/qc_photonic.jl",
     "\"modes\" => [2c, vc], \"eta\" => 1 / 3,", "\"modes\" => [2c, vc], \"eta\" => 0.3,", ["qc"]),
    ("support-preserving rounding disabled", "gui/server/qc_photonic.jl",
     "    k == 0 && (k = x > 0 ? 1 : -1)\n", "", ["qc"]),
    ("squeezing r = 2√(ηI)", "gui/server/spdc_api.jl", "    r = sqrt(ηI * I)", "    r = 2sqrt(ηI * I)", ["spdc"]),
    ("3ρ ≥ P flag inverted to 3ρ ≤ P", "src/vacuumqed.jl", "three_rho_P = 3ρ - P >= -tol * scale",
     "three_rho_P = P - 3ρ >= -tol * scale", ["invariants", "vacuum"]),
    ("tangential NEC drops the flux term", "src/vacuumqed.jl",
     "nulls = (ρ + P1 - 2Tm[1, 2], ρ + P1 + 2Tm[1, 2], ρ + P2 - 2Tm[1, 3], ρ + P2 + 2Tm[1, 3])",
     "nulls = (ρ + P1, ρ + P1, ρ + P2, ρ + P2) .+ 1e-3 * abs(ρ)", ["invariants", "vacuum"]),
    ("Pareto dominance uses > only one objective", "gui/server/doe.jl",
     "dom(j, i) = rows[j][ka] >= rows[i][ka] && rows[j][kb] >= rows[i][kb]",
     "dom(j, i) = rows[j][ka] >= rows[i][ka]", ["doe"]),
])
