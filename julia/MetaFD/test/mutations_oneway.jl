# Deliberate errors in the one-way photonic processor (src/oneway.jl); each must fail t_oneway.jl.
for (name, old, new) in (
    ("GHZ phase of the click pattern ignored", "w = [v[1], v[8] / r]", "w = [v[1], v[8]]"),
    ("bunched photons not normalised in the GHZ tile", "sqrt(prod(factorial(count(==(x), o)) for x in unique(o)))", "1"),
    ("link tile merges", "link_matrix(t = π / 2;", "link_matrix(t = 0.0;"),
    ("bunched photons not normalised in the link tile", "permanent(M[[i, j], [a, b]]) / (i == j ? sqrt(2) : 1.0)", "permanent(M[[i, j], [a, b]])"),
    ("possible click pairs counted as impossible", "if T(ideal, i, j) < 1e-9)", "if T(ideal, i, j) < 1)"),
    ("failed link taken for a link", "link = real(q) < 0", "link = true"),
    ("read tile a quarter turn off", "cis(theta - π / 2)", "cis(theta)"),
    ("small phase rounded to zero", "abs(x) > 1e-12 && k == 0 ? copysign(s, x) : k * s", "k * s"),
    ("sign of a small phase lost", "copysign(s, x)", "s"),
    ("start in |+>", "P = [copy(H) for _ in 1:n]", "P = [H * H for _ in 1:n]"),
    ("phase of the short form", "a = angle(U[2, 1] / U[1, 1]); push!", "a = 0.0; push!"),
    ("nodes without limit", "used[r] == maxcz && (push!(steps", "false && (push!(steps"),
    ("H H does not cancel", "if a[q] == 0 && !isempty(own[q])", "if false && !isempty(own[q])"),
    ("H H cancels across a phase", "if a[q] == 0 && !isempty(own[q])", "if !isempty(own[q])"),
    ("X forgets its phase", "h!(q[1]); z!(q[1], Float64(π)); h!(q[1])", "h!(q[1]); h!(q[1])"),
    ("setting not adapted to a flip", "th = (-1)^x[q] * a", "th = a"),
    ("phase of a failed link forgotten", "pa += l.pa; pb += l.pb; l.link", "l.link && (pa += l.pa; pb += l.pb); l.link"),
    ("flip not passed on as a phase", "phi[q] = π * x[q] + pb", "phi[q] = pb"),
    ("flip not passed through a controlled sign", "phi[r] += pb + π * xq", "phi[r] += pb"),
    ("operator of the tile transposed", "node * transpose(E)", "node * E"),
    ("photons that do not interfere: weight", "sqrt(2 / l.p)", "sqrt(1 / l.p)"),
    ("GPU kernel: wrong partner", "@inbounds psi[i+d+1] = c * x + e * y\nend", "@inbounds psi[i+d+1] = b * x + e * y\nend"),
    ("one photon per link", "survive = eta^(nn + 2k * links)", "survive = eta^(nn + k * links)"),
    ("chance to run short", "1 - (1 - 0.5^k)^links", "0.5^k"),
    ("boosted fusion uses wrong B prep", "P8[1:2, 1:2] = H2; P8[3:4, 3:4] = B", "P8[1:2, 1:2] = H2; P8[3:4, 3:4] = H2"))
    push!(MUTATIONS, ("oneway: $name", "src/oneway.jl", old, new, ["oneway"]))
end
