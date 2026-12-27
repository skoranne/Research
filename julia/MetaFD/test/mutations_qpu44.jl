# Deliberate errors in the 4x4 chip (src/qpu44.jl) and the seam model (src/qpuqec.jl); each must fail t_qpu44.jl.
for (name, file, old, new) in (
    ("diagonal sites count as neighbours", "src/qpu44.jl", "abs(p[1] - q[1]) + abs(p[2] - q[2]) == 1)", "max(abs(p[1] - q[1]), abs(p[2] - q[2])) == 1)"),
    ("swap without its middle cx", "src/qpu44.jl", "for (u, v) in ((a, b), (b, a), (a, b));", "for (u, v) in ((a, b), (a, b));"),
    ("swap forgets the qubit it displaces", "src/qpu44.jl", "k === nothing || (pos[k] = a)", "nothing"),
    ("measurement left on the old site", "src/qpu44.jl", "push!(out, (; o..., q = pos[o.q+1]))", "push!(out, o)"),
    ("router stops one step early", "src/qpu44.jl", "while !adjacent(g, pos[q[1]+1], pos[q[2]+1])", "while !adjacent(g, pos[q[1]+1], pos[q[2]+1]) && !adjacent(g, step_to(g, pos[q[1]+1], pos[q[2]+1]), pos[q[2]+1])"),
    ("detector loss ignored", "src/qpu44.jl", "part[\"detector\"] = 1 - detector;", ""),
    ("chips not filled up", "src/qpuqec.jl", "fill_ = (fill_ + 1) % size", "fill_ = (fill_ + 1) % (size + 1)"),
    ("seam loss not applied", "src/qpuqec.jl", "es = 1 - (1 - eps) * (1 - seam_loss);", "es = eps;"),
    ("flagged errors stay unseen", "src/qpuqec.jl", "(1 - 2merge * (1 - flag))", "(1 - 2merge)"),
    ("distillation ignored on seams", "src/qpuqec.jl", "eff_ss = seam_mode === :distilled ? distilled_sign(seam_sign, merge) : seam_sign", "eff_ss = seam_sign"),
    ("distillation ignores local gate noise floor", "src/qpuqec.jl", "p_loc = 2 * p_local * (1 - p_local)", "p_loc = 0.0"),
    ("heralded seam still adds direct loss", "src/qpuqec.jl", "eff_es = seam_mode === :direct ? es : 1 - (1 - eps) * (1 - wait_loss)", "eff_es = es"),
    ("final-photon loss only marks one side", "src/qpuqec.jl", "(1 - b)^(m - 2) * (1 - eps)^2 * c^(n - 1)", "(1 - b)^(m - 2) * (1 - eps) * c^(n - 1)"))
    push!(MUTATIONS, ("qpu44: $name", file, old, new, ["qpu44"]))
end
