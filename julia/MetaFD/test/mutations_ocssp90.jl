# Mutations of src/ocs_sp90.jl and of what the all-nitride redesign added to src/pic2d.jl, src/pic_trans.jl and
# src/pic_thermal.jl, killed by test/t_ocssp90_models.jl (mode solvers, bend shapes, technology) and test/t_ocssp90_fdtd.jl.
push!(MUTATIONS, ("ocssp90: lateral slab of the strip index in the polarisation of the film", "src/ocs_sp90.jl",
    "isnan(ns) ? NaN : pic_slab_mode(ns, n_clad, w, lam; pol = pol == :te ? :H : :E).neff", "isnan(ns) ? NaN : pic_slab_mode(ns, n_clad, w, lam; pol = pol == :te ? :E : :H).neff", ["ocssp90_models"]))
push!(MUTATIONS, ("ocssp90: thermo-optic coefficient without the cladding", "src/ocs_sp90.jl",
    "(dneff_dT = sc * dndT_core + sl * dndT_clad,", "(dneff_dT = sc * dndT_core,", ["ocssp90_models"]))
push!(MUTATIONS, ("ocssp90: bend phase without the decay of the coupling", "src/ocs_sp90.jl",
    "c1 * sum(exp(-extra((j - 0.5) * L / n) / ell) for j in 1:n) * L / n", "c1 * sum(exp(-extra((j - 0.5) * L / n)) for j in 1:n) * L / n", ["ocssp90_models"]))
push!(MUTATIONS, ("ocssp90: idle elements left in the heated state", "src/ocs_sp90.jl",
    "sp90_idle_unpowered(E::ElementModel) = ElementModel((E.t[2], E.t[1]), (E.leak[2], E.leak[1]))", "sp90_idle_unpowered(E::ElementModel) = E", ["ocssp90_models"]))
push!(MUTATIONS, ("ocssp90: heated elements of the output selector not counted", "src/ocs_sp90.jl",
    "count_ones(ri) + count_ones(ro) + count_ones(ti) + count_ones(to)", "count_ones(ri) + count_ones(ti) + count_ones(to)", ["ocssp90_models"]))
push!(MUTATIONS, ("ocssp90: two-polarisation coupler search looks at the first polarisation only", "src/ocs_sp90.jl",
    "for ((c0, c1), ne) in zip(fits, neffs))", "for ((c0, c1), ne) in zip(fits[1:1], neffs[1:1]))", ["ocssp90_models"]))
push!(MUTATIONS, ("ocssp90: TM stack operator without the permittivity weights", "src/pic_trans.jl",
    "[sqrt(e[i] * e[i+1]) * a[i] / dx^2 for i in 1:N-1]", "[1 / dx^2 for i in 1:N-1]", ["ocssp90_models"]))
push!(MUTATIONS, ("ocssp90: semi-vectorial operators of the two polarisations exchanged", "src/pic_trans.jl",
    "along(a, b, i, j) = pol == :te ? a != i : pol == :tm ? b != j : false", "along(a, b, i, j) = pol == :te ? b != j : pol == :tm ? a != i : false", ["ocssp90_models"]))
push!(MUTATIONS, ("ocssp90: semi-vectorial neighbour weight replaced by the scalar one", "src/pic_trans.jl",
    "push!(V, 2en / (eps[i, j] + en) / h^2)", "push!(V, 1 / h^2)", ["ocssp90_models"]))
push!(MUTATIONS, ("ocssp90: odd supermode projected on the symmetric part", "src/pic_trans.jl",
    "vec((U .- U[N:-1:1, :]) ./ 2)", "vec((U .+ U[N:-1:1, :]) ./ 2)", ["ocssp90_models"]))
push!(MUTATIONS, ("ocssp90: sine S-bend without its sine term", "src/pic2d.jl",
    "x0 + dx * (s - sin(2π * s) / (2π)), hypot(1.0, dx / Ls * (1 - cos(2π * s)))", "x0 + dx * s, hypot(1.0, dx / Ls * (1 - cos(2π * s)))", ["ocssp90_models"]))
push!(MUTATIONS, ("ocssp90: sine bulge reaches half its amplitude", "src/pic2d.jl",
    "u = s <= 0.5 ? 2s : 2 - 2s", "u = s <= 0.5 ? s : 1 - s", ["ocssp90_models"]))
push!(MUTATIONS, ("ocssp90: TM crossing without the crossing guide", "src/pic2d.jl",
    "[((x, y) -> bus(x, y) || bar(x, y), n_bus^2)])", "[((x, y) -> bus(x, y), n_bus^2)])", ["ocssp90_fdtd"]))
push!(MUTATIONS, ("ocssp90: heater trench that still conducts", "src/pic_thermal.jl",
    "(trench_at <= abs(xs[i]) <= trench_at + trench_w && ybot <= ys[j] < ytop) && (k[i, j] = 1e-6; c[i, j] = 1e-3)", "(trench_at <= abs(xs[i]) <= trench_at + trench_w && ybot <= ys[j] < ytop) && (c[i, j] = 1e-3)", ["ocssp90_fdtd"]))
push!(MUTATIONS, ("ocssp90: run length of a two-guide device ignores the settle factor", "src/pic2d.jl",
    "pic_run!(sim; T_end = sim.t0 + 5sim.tw + settle * ng * Ly + 10)", "pic_run!(sim; T_end = sim.t0 + 5sim.tw + ng * Ly + 10)", ["ocssp90_fdtd"]))
