# Mutations of src/pgocs.jl, killed by test/t_pgocs.jl.
push!(MUTATIONS, ("pgocs: line lookup uses the reversed difference", "src/pgocs.jl",
    "d1, _ = P.dpair[mod(i - j, P.n)]", "d1, _ = P.dpair[mod(j - i, P.n)]", ["pgocs"]))
push!(MUTATIONS, ("pgocs: crossing count drops the later-edge term", "src/pgocs.jl",
    "x[e] = (cnt - 1 - lt) + (below(r[e]) - lt)", "x[e] = (cnt - 1 - lt)", ["pgocs"]))
push!(MUTATIONS, ("pgocs: hub mesh crossings one-sided", "src/pgocs.jl",
    "ti * (H - 1 - to) + (H - 1 - ti) * to, xl", "ti * (H - 1 - to), xl", ["pgocs"]))
push!(MUTATIONS, ("pgocs: trace ignores the output selector", "src/pgocs.jl",
    "(pr.sel_out[b] >= 0 && F.branch[j+1, pr.sel_out[b]+1] == k) ? b : 0", "b", ["pgocs"]))
push!(MUTATIONS, ("pgocs: hub terminal ignores the port member", "src/pgocs.jl",
    "F.slot[k+1, point_of(F, a)+1] * F.g + member_of(F, a)", "F.slot[k+1, point_of(F, a)+1] * F.g", ["pgocs"]))
push!(MUTATIONS, ("pgocs: floorplan side grows with the fill factor", "src/pgocs.jl",
    "side_mm = sqrt(ec.total * a1 / B.fill)", "side_mm = sqrt(ec.total * a1 * B.fill)", ["pgocs"]))
push!(MUTATIONS, ("pgocs: long-haul length ignores the link offset", "src/pgocs.jl",
    "llong = fp.side_mm * (1 + dl / F.dmax)", "llong = fp.side_mm", ["pgocs"]))
push!(MUTATIONS, ("pgocs: Clos routing length drops the inter-stage links", "src/pgocs.jl",
    "route_worst = 0.1 * 1.5 * (2S + blk)", "route_worst = 0.1 * 1.5 * blk", ["pgocs"]))
push!(MUTATIONS, ("pgocs: idle tree elements in the leaky state", "src/pgocs.jl",
    "st = onpath ? (sel >> l) & 1 : 0", "st = onpath ? (sel >> l) & 1 : 1", ["pgocs"]))
push!(MUTATIONS, ("pgocs: transfer matrix skips the hub multiplexer", "src/pgocs.jl",
    "tree_gain(E, dh, bwd[k+1, v+1], u) * tree_gain(E, ds, sout[b], F.rank[j+1, k+1])", "tree_gain(E, ds, sout[b], F.rank[j+1, k+1])", ["pgocs"]))
push!(MUTATIONS, ("pgocs: cross-state leak not squared", "src/pgocs.jl",
    "l1 = max((1 - 2kappa)^2, fl)", "l1 = max(abs(1 - 2kappa), fl)", ["pgocs"]))
push!(MUTATIONS, ("pgocs: polarisation loss counts one splitter", "src/pgocs.jl",
    "te = il_fabric + 2cascade_te * il_pbs_te", "te = il_fabric + cascade_te * il_pbs_te", ["pgocs"]))
push!(MUTATIONS, ("pgocs: modular fabric uses every hub port per point", "src/pgocs.jl",
    "g = radix ÷ (q + 1)", "g = radix ÷ q", ["pgocs"]))
push!(MUTATIONS, ("pgocs: Baer cosets step by the wrong factor", "src/pgocs.jl",
    "[[mod(c + a * t, P.n) for t in 0:b-1] for c in 0:a-1]", "[[mod(c + b * t, P.n) for t in 0:b-1] for c in 0:a-1]", ["pgocs"]))
push!(MUTATIONS, ("pgocs: dual lookup uses the second difference", "src/pgocs.jl",
    "d1, _ = P.dpair[mod(k2 - k1, P.n)]\n    mod(k1 + d1, P.n)", "_, d1 = P.dpair[mod(k2 - k1, P.n)]\n    mod(k1 + d1, P.n)", ["pgocs"]))
push!(MUTATIONS, ("pgocs: incidence switch ignores the memory-side tree", "src/pgocs.jl",
    "X[k+1, p+1] = tree_gain(E, d, sk, rk(k, p)) * tree_gain(E, d, sp, rp(p, k))", "X[k+1, p+1] = tree_gain(E, d, sk, rk(k, p))", ["pgocs"]))
push!(MUTATIONS, ("pgocs: folded ring keeps the plain order", "src/pgocs.jl",
    "fold_position(x::Integer, m::Integer) = x < cld(m, 2) ? 2x : 2 * (m - 1 - x) + 1", "fold_position(x::Integer, m::Integer) = x", ["pgocs"]))
