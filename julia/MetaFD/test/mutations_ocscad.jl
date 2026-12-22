# Mutations of src/ocs_cad.jl, killed by test/t_ocscad.jl.
push!(MUTATIONS, ("ocscad: insertion-loss verdict inverted", "src/ocs_cad.jl",
    "\"met\" => v[end] <= targ[\"il_max_dB\"]", "\"met\" => v[end] >= targ[\"il_max_dB\"]", ["ocscad"]))
push!(MUTATIONS, ("ocscad: JSON integers read as floats", "src/ocs_cad.jl",
    "v = any(c -> c in \".eE\", t) ? tryparse(Float64, t) : tryparse(Int, t)", "v = tryparse(Float64, t)", ["ocscad"]))
push!(MUTATIONS, ("ocscad: routing table stores (d2, d1)", "src/ocs_cad.jl",
    "\"difference_pairs\" => [[d, P.dpair[d]...] for d in 1:P.n-1]", "\"difference_pairs\" => [[d, reverse(P.dpair[d])...] for d in 1:P.n-1]", ["ocscad"]))
push!(MUTATIONS, ("ocscad: requests may use ports outside the selected set", "src/ocs_cad.jl",
    "a in ins || throw(ArgumentError(\"input \$a is not a used input port of this design\"))", "nothing", ["ocscad"]))
push!(MUTATIONS, ("ocscad: coherent return loss uses 10 log", "src/ocs_cad.jl",
    "\"coherent_worst_dB\" => r4(Rc + 20log10(nc))", "\"coherent_worst_dB\" => r4(Rc + 10log10(nc))", ["ocscad"]))
