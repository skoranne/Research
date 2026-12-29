# Mutations of src/pic2d.jl, killed by test/t_pic2d.jl.
push!(MUTATIONS, ("pic2d: TM slab mode without the eps ratio", "src/pic2d.jl",
    "2atan((pol == :E ? 1.0 : n1^2 / n2^2) * gam(ne) / kap(ne))", "2atan(gam(ne) / kap(ne))", ["pic2d"]))
push!(MUTATIONS, ("pic2d: forward/backward separation phase sign", "src/pic2d.jl",
    "Ap = (c3 .- c2 .* cis.(-th)) ./ (2im .* sin.(th))", "Ap = (c3 .- c2 .* cis.(th)) ./ (2im .* sin.(th))", ["pic2d"]))
push!(MUTATIONS, ("pic2d: harmonic and arithmetic means swapped", "src/pic2d.jl",
    "1 / (nn / ha + (1 - nn) / ar)", "1 / (nn / ar + (1 - nn) / ha)", ["pic2d"]))
push!(MUTATIONS, ("pic2d: MZI bar amplitude sign", "src/pic2d.jl",
    "bar0 = a * (b1 - b2)^2", "bar0 = a * (b1 + b2)^2", ["pic2d"]))
push!(MUTATIONS, ("pic2d: flattened-coupler interference term sign", "src/pic2d.jl",
    "sin(pb)^2 * cos(pa)^2 + cos(pb)^2 * sin(pa)^2 + 2sin(pa)", "sin(pb)^2 * cos(pa)^2 + cos(pb)^2 * sin(pa)^2 - 2sin(pa)", ["pic2d"]))
push!(MUTATIONS, ("pic2d: arm bump has half a period", "src/pic2d.jl",
    "amp * (1 - cos(2π * s)) / 2, hypot(1.0, amp * π / L * sin(2π * s))", "amp * (1 - cos(π * s)) / 2, hypot(1.0, amp * π / L * sin(2π * s))", ["pic2d"]))
push!(MUTATIONS, ("pic2d: port weight takes a cut cell as all core or all cladding", "src/pic2d.jl",
    "wt[t, k] = f_in / n_core^2 + (1.0 - f_in) / n_clad^2", "wt[t, k] = abs(u) <= wd[k] / 2 ? 1 / n_core^2 : 1 / n_clad^2", ["pic2d"]))
