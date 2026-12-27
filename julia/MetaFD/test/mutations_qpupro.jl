# Deliberate errors in the entanglement tests, guarded leaves, tunable tile, QEC with sign errors (t_qpupro.jl) and in the transpiler (t_qpuopt.jl).
for (name, file, old, new, t) in (
    ("PPT: no partial transpose", "src/qpuproof.jl", "eigvals(im * O * (F * C * F))", "eigvals(im * O * C)", "qpupro"),
    ("source: wrong correlation", "src/qpuproof.jl", "s = 2eta * sqrt(nbar * (1 + nbar))", "s = 2eta * sqrt(nbar)", "qpupro"),
    ("photons always alike", "src/qpuproof.jl", "alike(n, v) = [i == j ? 1.0 : sqrt(v)", "alike(n, v) = [i == j ? 1.0 : 1.0", "qpupro"),
    ("Mermin: wrong sign of a setting", "src/qpuproof.jl", "(π / 2, π / 2, 0.0, -1)]", "(π / 2, π / 2, 0.0, 1)]", "qpupro"),
    ("herald phase ignored", "src/qpuproof.jl", "P = ghz_clicks(S, (a - g, b, c); kw...)", "P = ghz_clicks(S, (a, b, c); kw...)", "qpupro"),
    ("leaf: unused leaf cut off without a sign", "src/qpuleaf.jl", "ph[1] += π * (a - 1); ph[2] += π * (b - 1);", "", "qpupro"),
    ("leaf: lost photons not seen", "src/qpuleaf.jl", "ka || (bad[1] = true); kb || (bad[2] = true);", "", "qpupro"),
    ("leaf: no merge errors", "src/qpuleaf.jl", "rand(rng) < oddsign(z, k + m - 1)", "false", "qpupro"),
    ("leaf: equator results not passed on", "src/qpuleaf.jl", "ph[1] += π * s[2]; ph[2] += π * s[1]", "ph[1] += π * s[1]; ph[2] += π * s[2]", "qpupro"),
    ("leaf: read phase of the tile ignored", "src/qpuleaf.jl", "t.read(i == 1 ? -(side_ == 1 ? l.pa : l.pb) : 0.0)", "t.read(0.0)", "qpupro"),
    ("tile tune: phases of the photons not free", "src/tiletune.jl", "* Diagonal([1, cis(x[6]), 1, cis(x[7])])", "", "qpupro"),
    ("QEC: short links not counted", "src/qpuqec.jl", "P = (1 - g)^k * c^k; tot = 0.0", "P = 0.0; tot = (1 - g)^k * c^k", "qpupro"),
    ("QEC: decoder ignores the syndrome", "src/qpuqec.jl", "d = decode(ch, at, prior, syn; osd) .⊻ err", "d = err", "qpupro"),
    ("QEC: OSD not run", "src/qpuqec.jl", "    l = lead(r); while l > 0 && piv[l] !== nothing; pv, pw = piv[l]; @inbounds for k in 1:W; r[k] ⊻= pv[k]; end; @inbounds for k in 1:Wn; sol[k] ⊻= pw[k]; end; l = lead(r); end", "    nothing", "qpupro"),
    ("tile parts: loss of the tuned columns ignored", "src/tiletune.jl", "loss = 1 - 10^(-cols * coupler_mdB / 1e4)", "loss = 1 - 10^(-3 * coupler_mdB / 1e4)", "qpupro"),
    ("controller: link signs not applied", "src/qpuclock.jl", "g.E, g.pa, g.pb, t_end, c.spare * c.leaf", "abs.(g.E), g.pa, g.pb, t_end, c.spare * c.leaf", "qpupro"),
    ("transpiler: Margolus gate with a wrong angle", "src/qpuopt.jl", "v = π / 4                                                                    # target 0", "v = π / 8                                                                    # target 0", "qpuopt"),
    ("transpiler: a control that is always 1 dropped as if 0", "src/qpuopt.jl", "i = findfirst(x -> all(view(B, :, x)), q); if i !== nothing;", "i = nothing; if i !== nothing;", "qpuopt"),
    ("transpiler: if treated as always taken", "src/qpuopt.jl", "free = o.cond !== nothing   ", "free = false   ", "qpuopt"),
    ("transpiler: h does not widen the reachable set", "src/qpuopt.jl", "M[:, q[1]] .= .!M[:, q[1]]; keep!(vcat(B, M))", "M[:, q[1]] .= .!M[:, q[1]]; keep!(M)", "qpuopt"),
    ("transpiler: dead gates before a reader dropped", "src/qpuopt.jl", "isempty(intersect(q, live))", "!(q[1] in live)", "qpuopt"),
    ("transpiler: cx run replaced without the x fix", "src/qpuopt.jl", "y[k] == x[k] || (y[k] ⊻ mask == x[k] || error(\"cx run: search failed\"); push!(out, qo_gate(\"x\", q[k]; like = run_[1])));", "y[k] == x[k] || y[k] ⊻ mask == x[k] || error(\"cx run: search failed\");", "qpuopt"),
    ("transpiler: cancellation looks past gates that do not commute", "src/qpuopt.jl", "elseif qc_commute(o.g, k.g); j -= 1; else; break; end", "else; j -= 1; end", "qpuopt"))
    push!(MUTATIONS, ("qpupro: $name", file, old, new, [t]))
end
