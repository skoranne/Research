# Mutations of src/ln_phc.jl (Lithium Niobate photonic crystal & TFLN waveguide regressions), killed by test/t_ln_phc.jl.
for (name, old, new) in (
    ("X-cut crystal birefringence swapped (no <-> ne)",
     "eps_core = cut === :xcut ? (no^2, ne^2, no^2) :",
     "eps_core = cut === :xcut ? (ne^2, no^2, no^2) :"),
    ("PMC mirror symmetry plane loses factor of 2",
     "ba_h[1] = T(2.0 / h)",
     "ba_h[1] = T(1.0 / h)"),
    ("octant symmetry-plane quadrature weight 0.5 dropped",
     "wx = (ox == 0.0 && i == 1) ? 0.5 : 1.0",
     "wx = 1.0"),
    ("periodic poling domain sign ignored in chi2 coupling",
     "s = poling === nothing ? 1.0 : Float64(poling(x))",
     "s = 1.0"),
    ("chi2 quantum zero-point prefactor off by 2",
     "sqrt(LNPHC_HBAR * ω1^2 * ω2 / (2.0 * MetaFD.EPS0))",
     "sqrt(LNPHC_HBAR * ω1^2 * ω2 / (8.0 * MetaFD.EPS0))"),
    ("two-photon splitting threshold loses harmonic factor 4 vs 2",
     "q_factor_needed = hypot(k1 / (2.0 * g), k2 / (4.0 * g))",
     "q_factor_needed = hypot(k1 / (2.0 * g), k2 / (2.0 * g))"),
)
    push!(MUTATIONS, ("ln_phc: $name", "src/ln_phc.jl", old, new, ["ln_phc"]))
end
