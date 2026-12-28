# Deliberate errors in the 2 x 2 photonic processor (src/{qpu22,chip2d,chi2pairs}.jl); each must fail t_qpu22.jl.
for (file, name, old, new) in (
    ("qpu22", "permanent: wrong power of two", "s / 2^(n - 1)", "s / 2^n"),
    ("qpu22", "permanent: sign of a term", "sg * p", "p"),
    ("qpu22", "coupler without the quarter turn", "im * sqrt(k)", "sqrt(k)"),
    ("qpu22", "rails of B in the order of A", "RAILS = ((2, 3), (5, 4)", "RAILS = ((2, 3), (4, 5)"),
    ("qpu22", "photon overlap taken once per pair", "prod(G[q[i], p[i]]", "prod(G[p[i], p[i]]"),
    ("qpu22", "two photons in one output rail not normalised", "(f * prod(factorial, occ))", "f"),
    ("qpu22", "two photons in one input rail not normalised", "f = prod(factorial, n)", "f = 1"),
    ("qpu22", "a qubit that clicks in both rails counts", ") != (occ[RAILS[q][2]] > 0)", ") | (occ[RAILS[q][2]] > 0)"),
    ("qpu22", "loss ignored", "eta^m * (1 - eta)^(n - m)", "1.0 * (n == m)"),
    ("qpu22", "pair number law", "mu^(k + l)", "mu^k"),
    ("qpu22", "sign of B D taken on ones", "(1 - b[2]) * (1 - b[3])", "b[2] * b[3]"),
    ("qpu22", "measurement without the conjugate", "compile_state(conj.(u0))", "compile_state(u0)"),
    ("qpu22", "graph state without signs", "[(-1)^sum(((m", "[(+1)^sum(((m"),
    ("chip2d", "gap measured between centres", "(s.sep - s.width - s.gap) / 2", "(s.sep - s.gap) / 2"),
    ("chip2d", "guides may miss the grid", "(s.sep, s.margin)) ||", "(s.h,)) ||"),
    ("chip2d", "index step from the vacuum index", "lam / (2π * s.Lp * (f(", "lam / (2π * s.Lp * 1.3 * (f("),
    ("chip2d", "phase section not driven", "(on ? dn[", "(on ? 0 * dn["),
    ("chip2d", "monitor planes more than half a wave apart", "round(Int, 0.128 / h)", "round(Int, 0.32 / h)"),
    ("chi2pairs", "power instead of photon number", "/ w(li) / (abs2(d[1]) / w(ls))", "/ abs2(d[1])"),
    ("chi2pairs", "idler read at the seed wavelength", "abs2(a[2])", "abs2(a[1])"))
    push!(MUTATIONS, ("qpu22 $file: $name", "src/$file.jl", old, new, ["qpu22"]))
end
