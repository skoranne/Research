# Mutations of src/pg_llm.jl and src/pic_thermal.jl, killed by test/t_pgllm.jl.
push!(MUTATIONS, ("pgllm: slot shift taken modulo the wrong residue", "src/pg_llm.jl",
    "[minimum(d for d in P.D if mod(d, a) == t) for t in 0:a-1]", "[minimum(d for d in P.D if mod(d, a) == mod(t + 1, a)) for t in 0:a-1]", ["pgllm"]))
push!(MUTATIONS, ("pgllm: pooled memory keeps a full copy per module", "src/pg_llm.jl",
    "weight_bytes_pooled = n * cld(W, a)", "weight_bytes_pooled = n * W", ["pgllm"]))
push!(MUTATIONS, ("pgllm: schedule check ignores incidence", "src/pg_llm.jl",
    "all(mod(att[k+1] - k, n) in P.D for k in 0:n-1) || return false", "true || return false", ["pgllm"]))
push!(MUTATIONS, ("pgllm: slot time ignores the number of shards", "src/pg_llm.jl",
    "slot_us = 1e6 / (engine.tok_s * a)", "slot_us = 1e6 / engine.tok_s", ["pgllm"]))
push!(MUTATIONS, ("thermal: P_pi without the factor two", "src/pic_thermal.jl",
    "P_pi_mW = 1e3 * lam * 1e-6 / (2 * dndT * R)", "P_pi_mW = 1e3 * lam * 1e-6 / (dndT * R)", ["pgllm"]))
push!(MUTATIONS, ("thermal: heat sink conductance halved", "src/pic_thermal.jl",
    "j == 1 && add(me, me, 2k[i, j])", "j == 1 && add(me, me, k[i, j])", ["pgllm"]))
push!(MUTATIONS, ("pgllm: shard plan charged to every module in full", "src/pg_llm.jl",
    "weight_bytes_pooled = sum(Int(shard_bytes[mod(p, a)+1]) for p in 0:n-1)", "weight_bytes_pooled = n * sum(Int.(shard_bytes))", ["pgllm"]))
