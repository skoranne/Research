# OpenQASM 2.0 to a plan for the clocked processor (qpuclock.jl). Needs the studio's reader (gui/server/qc_qasm.jl) and QPUClock.
"Plan of a program: gates lowered to one-qubit gates and controlled signs, with its measurements, resets and `if`."
function qasm_plan(src; maxq = 10^6, reorder = true)
    raw = Any[]; c = qc_parse(src; maxq, ops = raw); nc = sum(Int[r[2] for r in c.cregs]); ops = QPUClock.Op[]; id = 0; H = qc_matrix("h", Float64[]); mats = Dict{Any,Matrix{ComplexF64}}(); any(w -> occursin("opaque", w), c.warnings) && throw(ApiError(400, "opaque gate"))
    for (kind, a, b, cond, val) in ((o[1], o[2], o[1] == "gate" ? 0 : o[3], o[end-1], o[end]) for o in raw)
        cb = cond === nothing ? Int[] : collect(cond[1]+1:cond[1]+cond[2])
        if kind == "gate"
            for g in qc_lower(c.gates[a])
                q = g.qubits .+ 1; o(k, i; kw...) = push!(ops, QPUClock.Op(k, i; cond = cb, val, kw...))
                if g.name == "cx"; o(:u, q[2]; U = H); o(:cz, q[1]; r = q[2]); o(:u, q[2]; U = H)
                elseif g.name == "cz"; o(:cz, q[1]; r = q[2])
                else; o(:u, q[1]; U = get!(() -> qc_matrix(g.name, g.params), mats, (g.name, g.params))); end
            end
        else; id += 1; push!(ops, QPUClock.Op(Symbol(kind), a + 1; cb = kind == "measure" ? b + 1 : 0, cond = cb, val, id)); end
    end
    QPUClock.plan(c.n, nc, ops; reorder)
end
