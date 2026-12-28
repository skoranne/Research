# Deliberate errors in Quantum BCH QEC & non-cryo PIC analysis (src/qpu_bch.jl); each must fail t_qpu_bch.jl.
for (name, old, new) in (
    ("dual-containing test inverted", "dual_ok = (gf2_poly_mod(h_rec, g) == 0)", "dual_ok = true"),
    ("EA-QBCH forgets ebits", "k_ea = 2 * b.k_cl - b.n + c", "k_ea = 2 * b.k_cl - b.n"),
    ("GB-BCH drops BCH factor divisibility", "gf2_poly_mod(p, mp) == 0 && push!(trins, (0, i, j))", "push!(trins, (0, i, j))"),
    ("concat BCH starts sum at t instead of t+1", "for j in (t_out + 1):n_out", "for j in t_out:n_out"),
    ("noisy outer concat drops ancilla chiplets", "total_chips = n_out + 2 * r_out", "total_chips = n_out"),
    ("non-cryo facet loss omitted", "\"1x two-tip exit facet\" => 0.10", "\"1x two-tip exit facet\" => 0.0"))
    push!(MUTATIONS, ("qpu_bch: $name", "src/qpu_bch.jl", old, new, ["qpu_bch"]))
end
