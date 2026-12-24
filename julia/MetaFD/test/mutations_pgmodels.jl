# Mutations of src/pg_models.jl (several models on one server), killed by test/t_pgmodels.jl.
push!(MUTATIONS, ("pgmodels: groups overlap", "src/pg_models.jl", "[(k ÷ a) * a + c for k", "[(k % a) * a + c for k", ["pgmodels"]))
push!(MUTATIONS, ("pgmodels: check ignores the number of listeners", "src/pg_models.jl", "    all(==(a), hears)", "    true", ["pgmodels"]))
push!(MUTATIONS, ("pgmodels: check ignores the model of a module", "src/pg_models.jl", "model[p] in (-1, c) || return false; ", "", ["pgmodels"]))
push!(MUTATIONS, ("pgmodels: idle engines keep a module awake", "src/pg_models.jl", "length(Set(W[k, choice[k]+1] for k in eachindex(choice) if choice[k] >= 0))", "length(Set(W[k, max(choice[k], 0)+1] for k in eachindex(choice)))", ["pgmodels"]))
push!(MUTATIONS, ("pgmodels: search that looks for spread engines", "src/pg_models.jl", "if g >= 0 || rand(rng) < exp(g / T)", "if g <= 0 || rand(rng) < exp(-g / T)", ["pgmodels"]))
push!(MUTATIONS, ("pgmodels: Erlang recursion without the load", "src/pg_models.jl", "b = E * b / (i + E * b)", "b = E * b / (i + b)", ["pgmodels"]))
push!(MUTATIONS, ("pgmodels: refused sessions not weighted by demand", "src/pg_models.jl", "sum(s * erlang_b(m, s * E) for", "sum(erlang_b(m, s * E) / length(share) for", ["pgmodels"]))
push!(MUTATIONS, ("pgmodels: change of model without the wait for a frame", "src/pg_models.jl", "(ceil(settle_us / frame_us)) * frame_us", "settle_us", ["pgmodels"]))
