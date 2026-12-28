# Deliberate errors in src/qpuqec.jl; each must fail t_qpuqec.jl.
for (name, old, new) in (
    ("logical operators of the wrong kind", "piv = reduce!(pack(c.HX)); N = nullspace2(c.HZ); L", "piv = reduce!(pack(c.HZ)); N = nullspace2(c.HX); L"),
    ("partner's photons cannot be lost", "q = (1 - eps) / 2", "q = 0.5"),
    ("spare photons cannot be lost", "(1 - eps)^(1 + spare * links)", "(1 - eps)"),
    ("lines not checked", "|| error(\"\$p is not a line through 0\")", "|| nothing"),
    ("distance counts trivial operators", "> l && (best = w)", ">= l && (best = w)"),
    ("measurement errors touch one layer", "set!(v, det(i, t)); set!(v, det(i, t + 1)); push!", "set!(v, det(i, t)); push!"),
    ("common qubit missing", "hcat(circulant(D, N), trues(N))", "hcat(circulant(D, N), falses(N))"))
    push!(MUTATIONS, ("qpuqec: $name", "src/qpuqec.jl", old, new, ["qpuqec"]))
end
