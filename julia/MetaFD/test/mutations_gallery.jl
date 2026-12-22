# Mutations of the add-on src/gallery.jl, killed by test/t_gallery.jl.
push!(MUTATIONS, ("gallery Bragg low-index layer uses the high index", "src/gallery.jl",
    "dH = λ0 / 4nH; dL = λ0 / 4nL", "dH = λ0 / 4nH; dL = λ0 / 4nH", ["gallery"]))
push!(MUTATIONS, ("gallery Bragg admittance exponent pairs instead of 2 pairs", "src/gallery.jl",
    "Y = ns * (nH / nL)^(2pairs)", "Y = ns * (nH / nL)^(pairs)", ["gallery"]))
push!(MUTATIONS, ("gallery TMM phase thickness loses the index", "src/gallery.jl",
    "δ = 2π * n * t / λ", "δ = 2π * t / λ", ["gallery"]))
push!(MUTATIONS, ("gallery TMM transmittance drops the substrate index", "src/gallery.jl",
    "4n0 * ns / abs2(n0 * B + C)", "4n0 / abs2(n0 * B + C)", ["gallery"]))
push!(MUTATIONS, ("gallery cell mean ignores the last segment", "src/gallery.jl",
    "hi = k == length(ev) ? Inf : bnd[k]", "hi = k == length(ev) ? bnd[k-1] : bnd[k]", ["gallery"]))
push!(MUTATIONS, ("gallery FDTD reflected field keeps the incident field", "src/gallery.jl",
    "R = abs2.(FR .- F0) ./ abs2.(F0)", "R = abs2.(FR) ./ abs2.(F0)", ["gallery"]))
push!(MUTATIONS, ("gallery FDTD transmittance without the index ratio", "src/gallery.jl",
    "T = (ns / n0) .* abs2.(FT) ./ abs2.(F0)", "T = abs2.(FT) ./ abs2.(F0)", ["gallery"]))
push!(MUTATIONS, ("gallery FDTD layer order starts with the low index", "src/gallery.jl",
    "for _ in 1:pairs, (n, t) in ((nH, d.dH), (nL, d.dL))\n        push!(ev, n^2)", "for _ in 1:pairs, (n, t) in ((nL, d.dL), (nH, d.dH))\n        push!(ev, n^2)", ["gallery"]))
