# Mutations of src/ocs_router.jl, killed by test/t_ocsrouter.jl.
push!(MUTATIONS, ("ocsrouter: repeated differences accepted as a configuration", "src/ocs_router.jl",
    "d = mod(x - y, n); seen[d+1] && return false", "d = mod(x - y, n); false && return false", ["ocsrouter"]))
push!(MUTATIONS, ("ocsrouter: group pattern ignores the member shift", "src/ocs_router.jl",
    "b = mod(t * i + d, n) * F.g + mod(s + e, F.g) + 1", "b = mod(t * i + d, n) * F.g + s + 1", ["ocsrouter"]))
push!(MUTATIONS, ("ocsrouter: a released output stays busy", "src/ocs_router.jl",
    "release!(a) = (b = perm[a]; b == 0 || (perm[a] = 0; busy[b] = false))", "release!(a) = (b = perm[a]; b == 0 || (perm[a] = 0))", ["ocsrouter"]))
push!(MUTATIONS, ("ocsrouter: stage bound counts one side only", "src/ocs_router.jl",
    "stage_lower_bound(N::Integer) = ceil(Int, 2 * log2(N) - 1e-12)", "stage_lower_bound(N::Integer) = ceil(Int, log2(N) - 1e-12)", ["ocsrouter"]))
push!(MUTATIONS, ("ocsrouter: bisection bound with the balanced-cut constant", "src/ocs_router.jl",
    "bis = 2 * (k - lam) * V / 9", "bis = (k - lam) * V / 4", ["ocsrouter"]))
push!(MUTATIONS, ("ocsrouter: a pattern overwrites busy outputs", "src/ocs_router.jl",
    "(b != 0 && a in ins && b in outs && perm[a] == 0 && !busy[b]) && connect!(a, b)", "(b != 0 && a in ins && b in outs && perm[a] == 0) && (perm[a] = b; busy[b] = true)", ["ocsrouter"]))
push!(MUTATIONS, ("ocsrouter: multiplier test without the translation", "src/ocs_router.jl",
    "sort(mod.(b .+ c, n)) == sort(tb) && (push!(out, (t, c)); break)", "sort(mod.(b, n)) == sort(tb) && (push!(out, (t, c)); break)", ["ocsrouter"]))
push!(MUTATIONS, ("ocsrouter: protection ignores the failed hubs of its own plane", "src/ocs_router.jl",
    "r = route(F, a, b; avoid = [h for (p, h) in failed if p == pl])", "r = route(F, a, b)", ["ocsrouter"]))
