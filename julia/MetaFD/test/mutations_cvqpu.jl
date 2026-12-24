# Mutations of src/cvqpu.jl (squeezed-light processor), killed by test/t_cvqpu.jl.
for (name, old, new) in (
    ("image sum over plate spacings a, not 2a (prefactor)", "/ (8π^2 * a^4)", "/ (16π^2 * a^4)"),
    ("half-space: s and p swapped in E_T", "ET += w * (rp - u^2 * rs)", "ET += w * (rs - u^2 * rp)"),
    ("two passes of gain per round trip", "m = sqrt(o.R1) * exp(-l + s * g)", "m = sqrt(o.R1) * exp(-l + 2s * g)"),
    ("noise of the back mirror forgotten", "back = 1 - o.R1 * exp(-l)", "back = 1 - exp(-l)"),
    ("noise distributed as if without gain", "V * exp(-x) + l * (abs(x) < 1e-9 ? 1 - x / 2 : -expm1(-x) / x)", "V * exp(-x) + (1 - exp(-l))"),
    ("threshold counts the output mirror twice", "(o.a1 * o.L - log(o.R1 * o.R2) / 2)", "(o.a1 * o.L - log(o.R1 * o.R2))"),
    ("pump decay: power instead of field", "-2expm1(-o.a2 * o.L / 2) / o.a2", "-expm1(-o.a2 * o.L) / o.a2"),
    ("harmonic field not squared in the film overlap", "sum(p1[i]^2 * p2[i] for", "sum(p1[i] * p2[i] for"),
    ("loss without vacuum noise", "W = S * V * S'; W -= S * S'", "W = S * V * S'; W -= I"),
    ("phase noise: diagonal block damped like a mean", "k = exp(-2sigma[i]^2)", "k = exp(-sigma[i]^2 / 2)"),
    ("homodyne of the conjugate quadrature", "Q[j, c] = cos(t); Q[j+m, c] = sin(t)", "Q[j, c] = -sin(t); Q[j+m, c] = cos(t)"),
    ("negativity without partial transposition", "f[collect(A).+m] .= -1", "f[collect(A).+m] .= 1"),
    ("wrong root of the quadratic for c", "c = (P.q + 1 - sqrt(P.q)) / P.n", "c = (P.q + 1 + sqrt(P.q)) / P.n"),
    ("signs of the mesh not carried through", "-t * d[m] * d[m+1]", "-t"),
    ("one layer of cell loss missing", "a^mesh_depth(m)", "a^(mesh_depth(m) - 1)"),
    ("lines not rotated by 90 degrees", "S[n+i, n+j] = im * sqrt(etaB)", "S[n+i, n+j] = sqrt(etaB)"),
    ("separability bound twice too easy", "10log10(2abs(M[i+1, k+1])", "10log10(4abs(M[i+1, k+1])"),
    ("other lines read like the lines of the pair", "(i in L || j in L) ? th[2] : th[3]", "th[2]"),
    ("pad ignores phase noise and imbalance", "clamp(etaB * (c * exp(-sigma^2) / v)^2 / etaA, 0.0, 1.0)", "1.0"),
    ("optimiser runs above the allowed gain", "exp(opo_gain(o)) <= xmax", "exp(opo_gain(o)) <= 0.999"),
    ("pump limit per chip applied to each source", "Pmax = Ptot / 2n", "Pmax = Ptot"),
    ("detector noise adds signal", "det = qe / (1 + val", "det = qe * (1 + val"),
    ("verdict ignores the squeezing target", "meets_dB = best.dB_err >= T[\"nullifier_dB\"]", "meets_dB = true"),
    ("laser ignores the switch loss", "laser = 2n * (drive + lo) / sw", "laser = 2n * (drive + lo)"),
)
    push!(MUTATIONS, ("cvqpu: " * name, "src/cvqpu.jl", old, new, ["cvqpu"]))
end
