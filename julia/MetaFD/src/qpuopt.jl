# QASM in, shorter QASM out: a transpiler for a machine on which every two-qubit gate costs a link. Needs the studio's reader (gui/server/qc_qasm.jl). The result is OpenQASM 2.0, so any simulator can check it.
#
# Passes, in this order:
#   1. cswap and swap are written with cx and ccx.
#   2. Reachable values: the program starts in |0..0>. While the set of basis states that can have an amplitude stays small it is followed exactly. On that set a controlled gate is often simpler than in general:
#      a control that is always 0 -> no gate; always 1 -> no control; a product of two controls that equals a sum (mod 2) of a few qubits -> cx gates instead of a ccx.
#      This is a classical simulation of the reachable set, so it helps only where few states are reachable; it uses the program and nothing else (no knowledge of the answer).
#   3. A ccx whose target is always 0 before it: three cx instead of six (Margolus' gate, which differs from ccx only by a sign that needs target 1).
#   4. Inverse pairs cancel and phases merge, across gates that commute with them.
#   5. A run of cx and x gates on up to six qubits is replaced by the shortest one that does the same on the reachable values (found by search from both ends).
#   6. In a program with measurements, gates at the end that touch only qubits that are never read any more are left out.
# Every pass keeps the state of the qubits at the end of what it replaces. A search that only kept the statistics of the readout would go too far: for small factoring circuits it ends in coin flips (Smolin, Smith, Vargo 2013).
# Measurements, resets and `if` keep their place; no gate moves across them on their qubits.

const QOP = NamedTuple{(:kind, :g, :q, :c, :cond, :val),Tuple{String,Any,Int,Int,Any,BigInt}}          # q, c: qubit and classical bit of a measurement or reset
qo_gate(n, q...; p = Float64[], like) = (kind = "gate", g = QcGate(n, collect(Int, q), collect(Float64, p)), q = -1, c = -1, cond = like.cond, val = like.val)
qo_qubits(o) = o.kind == "gate" ? o.g.qubits : [o.q]

"Smallest set of columns (at most `most`, with a possible constant 1) whose sum mod 2 is `f` on all rows of B; nothing if there is none."
function qo_sum(B, f, cols; most = 3)
    n = length(f); pick(S, c) = all(i -> xor(c, (B[i, q] for q in S)...) == f[i], 1:n)
    for c in (false, true); all(==(c), f) && return Int[], c; end
    for k in 1:most, S in qo_subsets(cols, k), c in (false, true); pick(S, c) && return S, c; end; nothing
end
qo_subsets(v, k) = k == 0 ? [Int[]] : [vcat(v[i], s) for i in eachindex(v) for s in qo_subsets(v[i+1:end], k - 1)]

"""qasm_optimize(src; most_states) -> (qasm, info). The optimised program has the same registers and the same probabilities of all measured bits and, for a program without measurements, the same state up to a phase."""
function qasm_optimize(src; most_states = 4096, maxq = 1024)
    raw = Any[]; c = qc_parse(src; maxq, ops = raw); any(w -> occursin("opaque", w), c.warnings) && throw(ApiError(400, "opaque gate")); n = c.n; ops = QOP[]
    for o in raw
        x = (kind = o[1], g = nothing, q = o[1] == "gate" ? -1 : Int(o[2]), c = o[1] == "measure" ? Int(o[3]) : -1, cond = o[end-1], val = BigInt(o[end]))
        if o[1] != "gate"; push!(ops, x); continue; end
        g = c.gates[o[2]]; q = g.qubits
        if g.name == "cswap"; push!(ops, qo_gate("cx", q[3], q[2]; like = x), qo_gate("ccx", q...; like = x), qo_gate("cx", q[3], q[2]; like = x))
        elseif g.name == "swap"; push!(ops, qo_gate("cx", q[1], q[2]; like = x), qo_gate("cx", q[2], q[1]; like = x), qo_gate("cx", q[1], q[2]; like = x))
        elseif g.name == "ccz"; push!(ops, qo_gate("h", q[3]; like = x), qo_gate("ccx", q...; like = x), qo_gate("h", q[3]; like = x))
        elseif g.name in ("cu1", "cp", "ccx", "cx", "cz"); push!(ops, (; x..., g))
        else; for l in qc_lower(g); push!(ops, (; x..., g = l)); end; end
    end
    before = qo_links(ops); seen = 0; low = ops
    for round_ in 1:8                                                                                                 # a cancelled pair can make more qubits constant, and the other way round
        new, k = qo_reach(qo_cancel(low), n, most_states); round_ == 1 && (seen = k); new = qo_dead(qo_cancel(new)); new = qo_linear(new, n, most_states); same = length(new) == length(low); low = new; same && break
    end
    low = reduce(vcat, [o.kind == "gate" && o.g.name in ("cu1", "cp", "ccx") ? QOP[(; o..., g = l) for l in qc_lower(o.g)] : [o] for o in low]; init = QOP[]); low = qo_cancel(low); (qasm = qo_write(low, c), info = (two_qubit_before = before, two_qubit_after = qo_links(low), states = seen))
end
qo_links(ops) = sum(o -> o.kind != "gate" ? 0 : (l = qc_lower(o.g); count(g -> length(g.qubits) == 2, l)), ops; init = 0)

"Pass 6."
function qo_dead(ops)
    any(o -> o.kind == "measure", ops) || return ops; live = Set{Int}(); keep = trues(length(ops))
    for i in length(ops):-1:1; o = ops[i]; q = qo_qubits(o); if o.kind == "reset" ? true : o.kind == "gate" && isempty(intersect(q, live)); (o.kind == "gate" || !(q[1] in live)) && (keep[i] = false); setdiff!(live, q); else; union!(live, q); end; end
    ops[keep]
end
"Shortest list of cx (i, j) that turns the columns `a` into `b`, each column the values of one qubit on all reachable states, constants ignored; nothing if none is shorter than `most`."
function qo_shortest(a, b, mask, most)
    a == b && return Tuple{Int,Int}[]; n = length(a); nrm(x) = x & 1 == 1 ? ~x & mask : x; side = (Dict(a => (a, 0, 0)), Dict(b => (b, 0, 0))); front = [[a], [b]]
    path(D, x) = (p = Tuple{Int,Int}[]; while true; (y, i, j) = D[x]; i == 0 && return p; push!(p, (i, j)); x = y; end)
    for depth in 1:most-1
        k = length(front[1]) <= length(front[2]) ? 1 : 2; new = eltype(front[k])[]
        for x in front[k], i in 1:n, j in 1:n
            (i == j || x[i] == 0) && continue; y = Base.setindex(x, nrm(x[j] ⊻ x[i]), j); y[j] == 0 && k == 2 && x[j] == 0 && continue; haskey(side[k], y) && continue; side[k][y] = (x, i, j); push!(new, y)
            haskey(side[3-k], y) && return vcat(reverse(path(side[1], y)), path(side[2], y))
        end
        front[k] = new; (isempty(new) || length(side[1]) + length(side[2]) > 400_000) && return nothing
    end
    nothing
end
"Pass 5."
function qo_linear(ops, n, most)
    out = QOP[]; i = 1; lin(o) = o.kind == "gate" && o.cond === nothing && o.g.name in ("cx", "x")
    while i <= length(ops)
        lin(ops[i]) || (push!(out, ops[i]); i += 1; continue); j = i; while j < length(ops) && lin(ops[j+1]); j += 1; end; run_ = ops[i:j]; i = j + 1
        q = sort(unique(reduce(vcat, [o.g.qubits for o in run_]))); nc = count(o -> o.g.name == "cx", run_); if nc < 2 || length(q) > 6; append!(out, run_); continue; end
        B = qo_states(out, n, most); R = B === nothing ? BitMatrix([(r >> (k - 1)) & 1 == 1 for r in 0:2^length(q)-1, k in eachindex(q)]) : unique(B[:, q .+ 1]; dims = 1); m = size(R, 1); mask = m == 64 ? typemax(UInt64) : (UInt64(1) << m) - 1
        cols = [sum(UInt64(R[r, k]) << (r - 1) for r in 1:m) for k in eachindex(q)]; at = Dict(x => k for (k, x) in enumerate(q)); x = copy(cols); for o in run_; o.g.name == "x" ? (x[at[o.g.qubits[1]]] ⊻= mask) : (x[at[o.g.qubits[2]]] ⊻= x[at[o.g.qubits[1]]]); end
        nrm(v) = v & 1 == 1 ? ~v & mask : v; p = qo_shortest(Tuple(nrm.(cols)), Tuple(nrm.(x)), mask, nc); if p === nothing || length(p) >= nc; append!(out, run_); continue; end
        y = copy(cols); for (a, b) in p; push!(out, qo_gate("cx", q[a], q[b]; like = run_[1])); y[b] ⊻= y[a]; end
        for k in eachindex(q); y[k] == x[k] || (y[k] ⊻ mask == x[k] || error("cx run: search failed"); push!(out, qo_gate("x", q[k]; like = run_[1]))); end
    end
    out
end
"Reachable set after a list of operations (nothing: too large)."
qo_states(ops, n, most) = (r = Ref{Any}(nothing); qo_reach(ops, n, most; last = r); r[])

"Pass 2 and 3. The reachable set is a Bool matrix, one row for each basis state; `nothing` once it is too large."
function qo_reach(ops, n, most; last = Ref{Any}(nothing))
    B = falses(1, n); out = QOP[]; seen = 1
    keep!(M) = (M = unique(M; dims = 1); if size(M, 1) > most; B = nothing; else; B = M; seen = max(seen, size(M, 1)); end)
    for o in ops
        if B === nothing; push!(out, o); continue; end
        q = qo_qubits(o) .+ 1; free = o.cond !== nothing                                                                                   # under an `if` both ways are possible
        if o.kind == "measure"; push!(out, o); continue; end
        if o.kind == "reset"; push!(out, o); M = copy(B); M[:, q[1]] .= false; keep!(free ? vcat(B, M) : M); continue; end
        g = o.g; name = g.name
        if name in ("cz", "cu1", "cp"); any(x -> !any(view(B, :, x)), q) && continue
            i = findfirst(x -> all(view(B, :, x)), q); if i !== nothing; for l in qc_lower(QcGate("u1", [g.qubits[3-i]], [name == "cz" ? Float64(π) : g.params[1]])); push!(out, (; o..., g = l)); end; continue; end
            any(B[:, q[1]] .& B[:, q[2]]) && push!(out, o); continue
        elseif name in ("z", "s", "sdg", "t", "tdg", "rz"); any(view(B, :, q[1])) && push!(out, o); continue                                     # a phase on a qubit that is always 0
        elseif name in ("cx", "ccx")
            f = name == "cx" ? B[:, q[1]] : B[:, q[1]] .& B[:, q[2]]; t = q[end]; M = copy(B); M[:, t] .= xor.(M[:, t], f); r = qo_sum(B, f, setdiff(name == "cx" ? [q[1]] : vcat(q[1:2], setdiff(1:n, q)), t); most = name == "cx" ? 1 : 2)
            if r !== nothing; r[2] && push!(out, qo_gate("x", t - 1; like = o)); for s in r[1]; push!(out, qo_gate("cx", s - 1, t - 1; like = o)); end
            elseif !any(view(B, :, t)); a, b, y = g.qubits; v = π / 4                                                                    # target 0: Margolus' gate, exact there
                for l in (("ry", v), ("cx", b), ("ry", v), ("cx", a), ("ry", -v), ("cx", b), ("ry", -v)); l[1] == "cx" ? push!(out, qo_gate("cx", l[2], y; like = o)) : foreach(z -> push!(out, (; o..., g = z)), qc_lower(QcGate("ry", [y], [l[2]]))); end
            else; push!(out, o); end
            keep!(free ? vcat(B, M) : M)
        elseif name == "x"; push!(out, o); M = copy(B); M[:, q[1]] .= .!M[:, q[1]]; keep!(free ? vcat(B, M) : M)
        elseif name == "h"; push!(out, o); M = copy(B); M[:, q[1]] .= .!M[:, q[1]]; keep!(vcat(B, M))
        else; push!(out, o); B = nothing; end
    end
    last[] = B; out, B === nothing ? 0 : seen
end

"Pass 4: look back past commuting gates for an inverse or a phase to merge with."
function qo_cancel(ops)
    gs = copy(ops); i = 1
    while i <= length(gs)
        o = gs[i]; done = false
        if o.kind == "gate" && o.cond === nothing
            j = i - 1
            while j >= 1
                k = gs[j]; if isempty(intersect(qo_qubits(o), qo_qubits(k))); j -= 1; continue; end
                (k.kind != "gate" || k.cond !== nothing) && break
                if qc_inverse_pair(o.g, k.g); deleteat!(gs, i); deleteat!(gs, j); done = true; break
                elseif qc_isdiag1(o.g) && qc_isdiag1(k.g); new = qc_rz_named(o.g.qubits[1], qc_angle(k.g) + qc_angle(o.g))
                    if length(new) < 2; deleteat!(gs, i); deleteat!(gs, j); isempty(new) || insert!(gs, j, (; k..., g = new[1])); done = true; break; end; j -= 1
                elseif qc_commute(o.g, k.g); j -= 1; else; break; end
            end
        end
        i = done ? 1 : i + 1
    end
    gs
end
function qo_write(ops, c)
    io = IOBuffer(); println(io, "OPENQASM 2.0;\ninclude \"qelib1.inc\";"); off = 0
    qr = [(r[1], r[3], r[2]) for r in c.qregs]; cr = [(r[1], r[2], (off += r[2]) - r[2]) for r in c.cregs]                                     # name, size, first index
    nm(rs, i) = (r = only(r for r in rs if r[3] <= i < r[3] + r[2]); "$(r[1])[$(i - r[3])]")
    for r in qr; println(io, "qreg $(r[1])[$(r[2])];"); end; for r in cr; println(io, "creg $(r[1])[$(r[2])];"); end
    for o in ops
        o.cond === nothing || print(io, "if(", first(r[1] for r in cr if r[3] == o.cond[1] && r[2] == o.cond[2]), "==", o.val, ") ")
        if o.kind == "measure"; println(io, "measure ", nm(qr, o.q), " -> ", nm(cr, o.c), ";"); elseif o.kind == "reset"; println(io, "reset ", nm(qr, o.q), ";")
        else; g = o.g; println(io, g.name == "rz" ? "u1" : g.name, isempty(g.params) ? "" : "(" * join(qc_fmt.(g.params), ",") * ")", " ", join((nm(qr, x) for x in g.qubits), ","), ";"); end
    end
    String(take!(io))
end
