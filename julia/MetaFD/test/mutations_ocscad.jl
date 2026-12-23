# Mutations of src/ocs_cad.jl, killed by test/t_ocscad.jl.
push!(MUTATIONS, ("ocscad: insertion-loss verdict inverted", "src/ocs_cad.jl",
    "\"met\" => ilv <= targ[\"il_max_dB\"]", "\"met\" => ilv >= targ[\"il_max_dB\"]", ["ocscad"]))
push!(MUTATIONS, ("ocscad: JSON integers read as floats", "src/ocs_cad.jl",
    "v = any(c -> c in \".eE\", t) ? tryparse(Float64, t) : tryparse(Int, t)", "v = tryparse(Float64, t)", ["ocscad"]))
push!(MUTATIONS, ("ocscad: routing table stores (d2, d1)", "src/ocs_cad.jl",
    "\"difference_pairs\" => [[d, P.dpair[d]...] for d in 1:P.n-1]", "\"difference_pairs\" => [[d, reverse(P.dpair[d])...] for d in 1:P.n-1]", ["ocscad"]))
push!(MUTATIONS, ("ocscad: requests may use ports outside the selected set", "src/ocs_cad.jl",
    "a in ins || throw(ArgumentError(\"input \$a is not a used input port of this design\"))", "nothing", ["ocscad"]))
push!(MUTATIONS, ("ocscad: coherent return loss uses 10 log", "src/ocs_cad.jl",
    "\"coherent_worst_dB\" => r4(Rc + 20log10(nc))", "\"coherent_worst_dB\" => r4(Rc + 10log10(nc))", ["ocscad"]))
push!(MUTATIONS, ("ocscad: polarisation diversity does not double the area", "src/ocs_cad.jl",
    "area = (pol === nothing ? 1 : 2) * fp.area_mm2", "area = fp.area_mm2", ["ocscad"]))
push!(MUTATIONS, ("ocscad: element loss takes the best wavelength", "src/ocs_cad.jl",
    "reduce((x, y) -> max.(x, y), [il_matrix(F, B, E) for E in Es])", "reduce((x, y) -> min.(x, y), [il_matrix(F, B, E) for E in Es])", ["ocscad"]))
push!(MUTATIONS, ("ocscad: torus picture swaps rows and columns", "src/ocs_cad.jl",
    "x = mod(i, b); y = -mod(i, a)", "x = mod(i, a); y = -mod(i, b)", ["ocscad"]))
push!(MUTATIONS, ("ocscad: idle elements stay heated when the specification says unheated", "src/ocs_cad.jl",
    "idle == \"heated\" ? Es : [ElementModel((E.t[2], E.t[1]), (E.leak[2], E.leak[1])) for E in Es]", "Es", ["ocscad"]))
push!(MUTATIONS, ("ocscad: heater power bound taken as the mean", "src/ocs_cad.jl",
    "bound = sum(maximum(nh; dims = 2))", "bound = sum(nh) / size(nh, 2)", ["ocscad"]))
