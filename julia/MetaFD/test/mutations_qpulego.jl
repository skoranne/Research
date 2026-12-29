# Deliberate errors in src/qpulego.jl; each must fail t_qpulego.jl.
for (name, old, new) in (
    ("group addition ignores the second factor", "mod(ia + ib, g.l) * g.m + mod(ja + jb, g.m)", "mod(ia + ib, g.l) * g.m + ja"),
    ("invariance not checked", "translation_invariant(c, G) || error", "true || error"),
    ("module offset not subtracted", "part[node(G, t, e)] = kid[sub(G, e, T.tile[t, co[e+1]])]", "part[node(G, t, e)] = co[e+1]"),
    ("identity ignores external ends", "(typ(a), sub(G, el(a), k), typ(b), sub(G, el(b), k))", "(typ(a), sub(G, el(a), k), typ(b), el(b))"),
    ("facet counted once", "dB = stages * il_stage_dB + facets * facet_dB", "dB = stages * il_stage_dB + facet_dB"),
    ("heralding needs one photon", "ph = p_bsm * (1 - loss)^2", "ph = p_bsm * (1 - loss)"),
    ("Wilson without continuity centre", "c = (p + z^2 / (2n)) / d", "c = p"))
    push!(MUTATIONS, ("qpulego: $name", "src/qpulego.jl", old, new, ["qpulego"]))
end
