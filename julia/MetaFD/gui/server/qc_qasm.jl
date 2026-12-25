# Quantum computer page, part 1: OpenQASM 2.0 parser (qelib1 subset + user `gate` definitions), exact statevector
# simulator, lowering to the agreed basis {h, x, z, s, sdg, t, tdg, cz, cx, rz(θ)} and the peephole optimizer.
#
# Conventions
#   * qubits are numbered globally 0..n-1 in qreg declaration order; statevector index b = Σ_i q_i 2^i (Qiskit order),
#     bitstrings are printed q_{n-1} … q_0.
#   * a k-qubit gate matrix uses the textbook order: the FIRST listed qubit is the most significant bit
#     (cx a,b = |0⟩⟨0|⊗I + |1⟩⟨1|⊗X with a the control).
#   * lowering is exact up to a global phase (rz(θ) vs p(θ), u3 vs rz·ry·rz, ...); the equivalence check compares
#     statevectors / unitaries up to a global phase and reports it.
# Names are prefixed `qc_` / `Qc` (all server files share Main).

struct QcGate
    name::String
    qubits::Vector{Int}          # 0-based global indices
    params::Vector{Float64}
end
mutable struct QcCircuit
    n::Int
    gates::Vector{QcGate}
    qregs::Vector{Tuple{String,Int,Int}}    # (name, offset, size)
    cregs::Vector{Tuple{String,Int}}
    measures::Vector{Tuple{Int,String}}     # (qubit, "c[k]")
    warnings::Vector{String}
end
QcCircuit(n, gates) = QcCircuit(n, gates, [("q", 0, n)], Tuple{String,Int}[], Tuple{Int,String}[], String[])

const QC_MAXQ = 14

# ---------------------------------------------------------------- expressions
"Evaluate a QASM parameter expression (pi, numbers, + - * / ^, unary -, sin cos tan exp ln sqrt asin acos atan)."
function qc_eval(s::AbstractString, env::Dict{String,Float64} = Dict{String,Float64}())
    toks = String[]
    i = firstindex(s)
    while i <= lastindex(s)
        c = s[i]
        if isspace(c)
            i = nextind(s, i)
        elseif isdigit(c) || c == '.'
            j = i
            while j <= lastindex(s) && (isdigit(s[j]) || s[j] == '.' || s[j] in ('e', 'E') ||
                                        (s[j] in ('+', '-') && j > i && s[prevind(s, j)] in ('e', 'E')))
                j = nextind(s, j)
            end
            push!(toks, s[i:prevind(s, j)]); i = j
        elseif isletter(c) || c == '_' || c == 'π'
            j = i
            while j <= lastindex(s) && (isletter(s[j]) || isdigit(s[j]) || s[j] == '_' || s[j] == 'π')
                j = nextind(s, j)
            end
            push!(toks, s[i:prevind(s, j)]); i = j
        elseif c in "+-*/^(),"
            push!(toks, string(c)); i = nextind(s, i)
        else
            throw(ApiError(400, "bad character '$(c)' in expression \"$(s)\""))
        end
    end
    pos = Ref(1)
    peek() = pos[] <= length(toks) ? toks[pos[]] : ""
    next!() = (t = peek(); pos[] += 1; t)
    function expr()
        v = term()
        while peek() in ("+", "-")
            op = next!(); w = term(); v = op == "+" ? v + w : v - w
        end
        v
    end
    function term()
        v = power()
        while peek() in ("*", "/")
            op = next!(); w = power(); v = op == "*" ? v * w : v / w
        end
        v
    end
    function power()
        b = unary()
        if peek() == "^"
            next!(); return b^power()
        end
        b
    end
    function unary()
        peek() == "-" && (next!(); return -unary())
        peek() == "+" && (next!(); return unary())
        atom()
    end
    fns = Dict("sin" => sin, "cos" => cos, "tan" => tan, "exp" => exp, "ln" => log, "sqrt" => sqrt,
               "asin" => asin, "acos" => acos, "atan" => atan)
    function atom()
        t = next!()
        t == "" && throw(ApiError(400, "unexpected end of expression \"$(s)\""))
        if t == "("
            v = expr(); next!() == ")" || throw(ApiError(400, "missing ) in \"$(s)\"")); return v
        end
        (t == "pi" || t == "π") && return Float64(π)
        if haskey(fns, t)
            next!() == "(" || throw(ApiError(400, "function $(t) needs ( in \"$(s)\""))
            v = expr(); next!() == ")" || throw(ApiError(400, "missing ) in \"$(s)\"")); return fns[t](v)
        end
        haskey(env, t) && return env[t]
        x = tryparse(Float64, t)
        x === nothing && throw(ApiError(400, "unknown symbol \"$(t)\" in expression \"$(s)\""))
        x
    end
    res = expr()          # not `v`: that name would be shared with the closures above, and a + b would become 2b
    pos[] <= length(toks) && throw(ApiError(400, "trailing tokens in expression \"$(s)\""))
    res
end

"Split at top-level commas (not inside parentheses)."
function qc_splitargs(s::AbstractString)
    out = String[]; depth = 0; cur = IOBuffer()
    for c in s
        if c == '(' ; depth += 1
        elseif c == ')'; depth -= 1
        end
        if c == ',' && depth == 0
            push!(out, strip(String(take!(cur))))
        else
            write(cur, c)
        end
    end
    last = strip(String(take!(cur)))
    isempty(last) || push!(out, last)
    out
end

# ---------------------------------------------------------------- gate library
const QC_ARITY = Dict("id" => (1, 0), "x" => (1, 0), "y" => (1, 0), "z" => (1, 0), "h" => (1, 0), "s" => (1, 0), "sdg" => (1, 0),
    "t" => (1, 0), "tdg" => (1, 0), "sx" => (1, 0), "sxdg" => (1, 0), "rx" => (1, 1), "ry" => (1, 1), "rz" => (1, 1),
    "u1" => (1, 1), "p" => (1, 1), "u2" => (1, 2), "u3" => (1, 3), "u" => (1, 3), "U" => (1, 3),
    "cx" => (2, 0), "CX" => (2, 0), "cz" => (2, 0), "cy" => (2, 0), "ch" => (2, 0), "swap" => (2, 0),
    "crx" => (2, 1), "cry" => (2, 1), "crz" => (2, 1), "cu1" => (2, 1), "cp" => (2, 1), "cu3" => (2, 3), "rzz" => (2, 1),
    "ccx" => (3, 0), "cswap" => (3, 0), "ccz" => (3, 0))

function qc_u3(θ, φ, λ)
    ComplexF64[cos(θ / 2) -cis(λ) * sin(θ / 2); cis(φ) * sin(θ / 2) cis(φ + λ) * cos(θ / 2)]
end
"Controlled version (control = most significant qubit) of a k-qubit matrix."
qc_ctrl(U) = (d = size(U, 1); M = Matrix{ComplexF64}(I, 2d, 2d); M[d+1:2d, d+1:2d] = U; M)

function qc_matrix(name::AbstractString, p::AbstractVector)
    s2 = 1 / sqrt(2)
    name == "id" && return ComplexF64[1 0; 0 1]
    name == "x" && return ComplexF64[0 1; 1 0]
    name == "y" && return ComplexF64[0 -im; im 0]
    name == "z" && return ComplexF64[1 0; 0 -1]
    name == "h" && return ComplexF64[s2 s2; s2 -s2]
    name == "s" && return ComplexF64[1 0; 0 im]
    name == "sdg" && return ComplexF64[1 0; 0 -im]
    name == "t" && return ComplexF64[1 0; 0 cis(π / 4)]
    name == "tdg" && return ComplexF64[1 0; 0 cis(-π / 4)]
    name == "sx" && return ComplexF64[1+im 1-im; 1-im 1+im] ./ 2
    name == "sxdg" && return ComplexF64[1-im 1+im; 1+im 1-im] ./ 2
    name == "rx" && return ComplexF64[cos(p[1] / 2) -im*sin(p[1] / 2); -im*sin(p[1] / 2) cos(p[1] / 2)]
    name == "ry" && return ComplexF64[cos(p[1] / 2) -sin(p[1] / 2); sin(p[1] / 2) cos(p[1] / 2)]
    name == "rz" && return ComplexF64[cis(-p[1] / 2) 0; 0 cis(p[1] / 2)]
    name in ("u1", "p") && return ComplexF64[1 0; 0 cis(p[1])]
    name == "u2" && return qc_u3(π / 2, p[1], p[2])
    name in ("u3", "u", "U") && return qc_u3(p[1], p[2], p[3])
    name in ("cx", "CX") && return qc_ctrl(qc_matrix("x", p))
    name == "cz" && return qc_ctrl(qc_matrix("z", p))
    name == "cy" && return qc_ctrl(qc_matrix("y", p))
    name == "ch" && return qc_ctrl(qc_matrix("h", p))
    name == "crx" && return qc_ctrl(qc_matrix("rx", p))
    name == "cry" && return qc_ctrl(qc_matrix("ry", p))
    name == "crz" && return qc_ctrl(qc_matrix("rz", p))
    name in ("cu1", "cp") && return qc_ctrl(qc_matrix("u1", p))
    name == "cu3" && return qc_ctrl(qc_u3(p[1], p[2], p[3]))
    name == "swap" && return ComplexF64[1 0 0 0; 0 0 1 0; 0 1 0 0; 0 0 0 1]
    name == "rzz" && return Diagonal(ComplexF64[cis(-p[1] / 2), cis(p[1] / 2), cis(p[1] / 2), cis(-p[1] / 2)]) |> Matrix
    name == "ccx" && return qc_ctrl(qc_ctrl(qc_matrix("x", p)))
    name == "ccz" && return qc_ctrl(qc_ctrl(qc_matrix("z", p)))
    name == "cswap" && return qc_ctrl(qc_matrix("swap", p))
    throw(ApiError(400, "no matrix for gate $(name)"))
end

# ---------------------------------------------------------------- parser
struct QcGateDef
    params::Vector{String}
    args::Vector{String}
    body::String
end

function qc_strip_comments(src::AbstractString)
    s = replace(src, r"/\*.*?\*/"s => m -> " " * "\n"^count(==('\n'), m))   # keep line numbers
    join([first(split(l, "//")) for l in split(s, '\n')], "\n")
end

"Split the program into statements; gate definitions `gate … { … }` are kept whole."
qc_statements(src::AbstractString) = first.(qc_statements_lines(src))
"Statements with the 1-based source line on which each starts."
function qc_statements_lines(src::AbstractString)
    out = Tuple{String,Int}[]; cur = IOBuffer(); depth = 0; line = 1; start = 0
    for c in src
        write(cur, c)
        c == '\n' && (line += 1)
        start == 0 && !isspace(c) && (start = line)
        if c == '{'; depth += 1
        elseif c == '}'
            depth -= 1
            depth < 0 && throw(ApiError(400, "line $(line): unbalanced }"))
            if depth == 0
                push!(out, (strip(String(take!(cur))), start)); start = 0
            end
        elseif c == ';' && depth == 0
            push!(out, (strip(String(take!(cur)))[1:end-1], start)); start = 0
        end
    end
    depth > 0 && throw(ApiError(400, "line $(start): unterminated { (missing })"))
    rest = strip(String(take!(cur)))
    isempty(rest) || push!(out, (rest, start))
    [(String(strip(a)), l) for (a, l) in out if !isempty(strip(a))]
end

# `ops`: a vector to collect the program in order, for a machine with classical control: ("gate", k, cond, val), ("measure", q, cbit, cond, val), ("reset", q, 0, cond, val) with k the index in `gates`, q from 0, classical bits numbered
# from 0 over all cregs, cond = (first bit, length) of the register tested by `if` or nothing. Without it, `if` is an error and `reset` only a warning.
"""qc_parse(src) -> QcCircuit.  Supported: OPENQASM 2.0; include "qelib1.inc"; qreg/creg; the qelib1 gates in QC_ARITY;
`gate` definitions (expanded inline, recursively); barrier (ignored); measure (recorded, terminal measurement assumed);
reset at the start only (no-op on |0…0⟩).  Register-wide arguments broadcast (`h q;`, `cx a, b;` with equal sizes)."""
function qc_parse(src::AbstractString; maxq::Int = QC_MAXQ, ops = nothing)
    stmts = qc_statements_lines(qc_strip_comments(src))
    qregs = Tuple{String,Int,Int}[]; cregs = Tuple{String,Int}[]
    defs = Dict{String,QcGateDef}()
    gates = QcGate[]; measures = Tuple{Int,String}[]; warns = String[]
    nq = Ref(0)
    regof(name) = (k = findfirst(r -> r[1] == name, qregs); k === nothing ? nothing : qregs[k])
    function resolve(arg::AbstractString)
        m = match(r"^([A-Za-z_]\w*)\s*\[\s*(\d+)\s*\]$", arg)
        if m !== nothing
            r = regof(m[1]); r === nothing && throw(ApiError(400, "unknown qreg $(m[1])"))
            k = parse(Int, m[2]); k < r[3] || throw(ApiError(400, "index $(k) out of range for qreg $(r[1])[$(r[3])]"))
            return [r[2] + k]
        end
        m = match(r"^([A-Za-z_]\w*)$", arg)
        m === nothing && throw(ApiError(400, "bad argument \"$(arg)\""))
        r = regof(m[1]); r === nothing && throw(ApiError(400, "unknown qreg $(m[1])"))
        collect(r[2]:r[2]+r[3]-1)
    end
    function apply!(name::AbstractString, params::Vector{Float64}, qs::Vector{Int}, depth::Int)
        depth > 40 && throw(ApiError(400, "gate definitions nested too deeply (recursive gate $(name)?)"))
        length(unique(qs)) == length(qs) || throw(ApiError(400, "gate $(name) applied to repeated qubits $(qs)"))
        if haskey(defs, name)
            d = defs[name]
            length(params) == length(d.params) || throw(ApiError(400, "gate $(name) expects $(length(d.params)) parameters"))
            length(qs) == length(d.args) || throw(ApiError(400, "gate $(name) expects $(length(d.args)) qubits"))
            env = Dict{String,Float64}(zip(d.params, params))
            qmap = Dict(zip(d.args, qs))
            for st in qc_statements(d.body)
                st = strip(st)
                (isempty(st) || startswith(st, "barrier")) && continue
                nm, ps, as = qc_call(st)
                apply!(nm, Float64[qc_eval(e, env) for e in ps], [get(() -> throw(ApiError(400, "unknown argument $(a) in gate $(name)")), qmap, a) for a in as], depth + 1)
            end
            return
        end
        ar = get(QC_ARITY, name, nothing)
        ar === nothing && throw(ApiError(400, "unsupported gate \"$(name)\" (not in the qelib1 subset and not defined with `gate`)"))
        ar[1] == length(qs) || throw(ApiError(400, "gate $(name) acts on $(ar[1]) qubit(s), got $(length(qs))"))
        ar[2] == length(params) || throw(ApiError(400, "gate $(name) takes $(ar[2]) parameter(s), got $(length(params))"))
        nm = name == "CX" ? "cx" : name == "U" ? "u3" : name == "u" ? "u3" : name
        push!(gates, QcGate(nm, qs, params)); ops === nothing || push!(ops, ("gate", length(gates), cond[]...))
    end
    cond = Ref{Any}((nothing, 0)); creg(name) = (k = findfirst(c -> c[1] == name, cregs); k === nothing && throw(ApiError(400, "unknown creg $(name)")); (sum(Int[c[2] for c in cregs[1:k-1]]), cregs[k][2]))
    for (st, ln) in stmts
      try
        cond[] = (nothing, 0)
        if ops !== nothing && (m = match(r"^if\s*\(\s*([A-Za-z_]\w*)\s*==\s*(\d+)\s*\)\s*(.*)$"s, st)) !== nothing; cond[] = (creg(m[1]), parse(BigInt, m[2])); st = m[3]; end
        if startswith(st, "OPENQASM")
            occursin(r"OPENQASM\s+2", st) || push!(warns, "only OpenQASM 2.0 is supported; got \"$(st)\"")
        elseif startswith(st, "include")
            occursin("qelib1.inc", st) || push!(warns, "include ignored: $(st)")
        elseif startswith(st, "qreg")
            m = match(r"^qreg\s+([A-Za-z_]\w*)\s*\[\s*(\d+)\s*\]$", st)
            m === nothing && throw(ApiError(400, "bad qreg: $(st)"))
            push!(qregs, (String(m[1]), nq[], parse(Int, m[2]))); nq[] += parse(Int, m[2])
            nq[] <= maxq || throw(ApiError(400, "$(nq[]) qubits: the exact statevector simulator is limited to $(maxq)"))
        elseif startswith(st, "creg")
            m = match(r"^creg\s+([A-Za-z_]\w*)\s*\[\s*(\d+)\s*\]$", st)
            m === nothing && throw(ApiError(400, "bad creg: $(st)"))
            push!(cregs, (String(m[1]), parse(Int, m[2])))
        elseif startswith(st, "gate ") || startswith(st, "gate\t")
            m = match(r"^gate\s+([A-Za-z_]\w*)\s*(?:\(([^)]*)\))?\s*([^{]*)\{(.*)\}$"s, st)
            m === nothing && throw(ApiError(400, "bad gate definition: $(first(st, 80))"))
            ps = m[2] === nothing ? String[] : String.(strip.(filter(!isempty, split(m[2], ','))))
            as = String.(strip.(filter(!isempty, split(m[3], ','))))
            defs[String(m[1])] = QcGateDef(ps, as, String(m[4]))
        elseif startswith(st, "opaque")
            push!(warns, "opaque gate ignored: $(st)")
        elseif startswith(st, "barrier")
            continue
        elseif startswith(st, "measure")
            m = match(r"^measure\s+(.+?)\s*->\s*(.+)$", st)
            m === nothing && throw(ApiError(400, "bad measure: $(st)"))
            qs = resolve(strip(m[1]))
            cm = match(r"^([A-Za-z_]\w*)\s*(?:\[\s*(\d+)\s*\])?$", strip(m[2]))
            for (k, q) in enumerate(qs)
                lab = cm === nothing ? strip(m[2]) : cm[2] === nothing ? "$(cm[1])[$(k-1)]" : strip(m[2])
                push!(measures, (q, lab))
                if ops !== nothing
                    cm === nothing && throw(ApiError(400, "bad classical bit in \"$(st)\"")); c0, cl = creg(cm[1]); i = cm[2] === nothing ? k - 1 : parse(Int, cm[2]); i < cl || throw(ApiError(400, "classical bit out of range in \"$(st)\"")); push!(ops, ("measure", q, c0 + i, cond[]...))
                end
            end
        elseif startswith(st, "reset")
            if ops !== nothing; for q in resolve(strip(st[6:end])); push!(ops, ("reset", q, 0, cond[]...)); end; continue; end
            isempty(gates) || push!(warns, "reset after gates is not supported (ignored): $(st)")
        elseif startswith(st, "if")
            throw(ApiError(400, "classically controlled operations (if) are not supported: $(st)"))
        else
            nm, ps, as = qc_call(st)
            params = Float64[qc_eval(e) for e in ps]
            lists = [resolve(a) for a in as]
            L = maximum(length.(lists); init = 1)
            all(l -> length(l) == 1 || length(l) == L, lists) || throw(ApiError(400, "register sizes differ in \"$(st)\""))
            for k in 1:L
                apply!(nm, params, [length(l) == 1 ? l[1] : l[k] for l in lists], 0)
            end
        end
      catch e
        e isa ApiError && throw(ApiError(e.status, "line $(ln): " * e.msg))
        e isa Union{OverflowError,ArgumentError,BoundsError,KeyError,MethodError,DomainError,InexactError} ||
            rethrow()
        throw(ApiError(400, "line $(ln): cannot parse \"$(first(st, 80))\" ($(first(sprint(showerror, e), 120)))"))
      end
    end
    isempty(qregs) && throw(ApiError(400, "no qreg declared"))
    QcCircuit(nq[], gates, qregs, cregs, measures, warns)
end

"Split `name(params) a, b` into (name, param strings, argument strings)."
function qc_call(st::AbstractString)
    m = match(r"^([A-Za-z_]\w*)\s*(\((?:[^()]++|(?2))*\))?\s*(.*)$"s, strip(st))        # balanced: rz(7/(12*pi)) q
    m === nothing && throw(ApiError(400, "cannot parse statement \"$(st)\""))
    ps = m[2] === nothing ? String[] : qc_splitargs(m[2][2:end-1])
    as = String.(strip.(filter(!isempty, split(m[3], ','))))
    String(m[1]), ps, as
end

# ---------------------------------------------------------------- statevector
"Apply a k-qubit matrix U (first listed qubit = MSB) to ψ in place (n qubits, index bit i = qubit i)."
function qc_apply!(ψ::Vector{ComplexF64}, U::AbstractMatrix, qs::Vector{Int})
    k = length(qs); d = 1 << k
    masks = [1 << q for q in qs]
    allm = sum(masks)
    idx = zeros(Int, d); buf = zeros(ComplexF64, d)
    for b in 0:length(ψ)-1
        (b & allm) == 0 || continue
        for j in 0:d-1
            o = b
            for t in 1:k
                ((j >> (k - t)) & 1) == 1 && (o |= masks[t])
            end
            idx[j+1] = o + 1
        end
        for j in 1:d; buf[j] = ψ[idx[j]]; end
        for i in 1:d
            s = zero(ComplexF64)
            @inbounds for j in 1:d; s += U[i, j] * buf[j]; end
            ψ[idx[i]] = s
        end
    end
    ψ
end
function qc_statevector(c::QcCircuit; init = nothing)
    ψ = init === nothing ? (v = zeros(ComplexF64, 1 << c.n); v[1] = 1; v) : copy(init)
    for g in c.gates
        qc_apply!(ψ, qc_matrix(g.name, g.params), g.qubits)
    end
    ψ
end
"Full unitary (n <= 8) column by column."
function qc_unitary(c::QcCircuit)
    N = 1 << c.n; U = zeros(ComplexF64, N, N)
    for j in 1:N
        e = zeros(ComplexF64, N); e[j] = 1
        U[:, j] = qc_statevector(c; init = e)
    end
    U
end
"(max |a - e^{iφ} b|, φ): distance up to a global phase (vectors or matrices)."
function qc_phase_dist(a, b)
    ov = sum(conj.(b) .* a)
    φ = abs(ov) < 1e-300 ? 0.0 : angle(ov)
    maximum(abs.(a .- cis(φ) .* b)), φ
end
qc_bits(i, n) = join(reverse([string((i >> k) & 1) for k in 0:n-1]))

# ---------------------------------------------------------------- lowering to the agreed basis
const QC_BASIS = ("h", "x", "z", "s", "sdg", "t", "tdg", "cz", "cx", "rz")
const QC_DIAG_ANGLE = Dict("z" => π, "s" => π / 2, "sdg" => -π / 2, "t" => π / 4, "tdg" => -π / 4)
qc_wrap(θ) = (x = mod(θ + π, 2π) - π; x <= -π + 1e-15 ? π : x)

"rz(θ) as named gates when θ is a multiple of π/4 (up to global phase), else rz(θ) with θ in (-π, π]."
function qc_rz_named(q::Int, θ::Real; tol = 1e-10)
    k = θ / (π / 4)
    if abs(k - round(k)) < tol
        r = mod(round(Int, k), 8)
        seq = (String[], ["t"], ["s"], ["s", "t"], ["z"], ["z", "t"], ["sdg"], ["tdg"])[r+1]
        return [QcGate(n, [q], Float64[]) for n in seq]
    end
    [QcGate("rz", [q], [qc_wrap(θ)])]
end

"Lower one gate to the basis (exact up to global phase)."
function qc_lower(g::QcGate)
    q = g.qubits; p = g.params
    G(n, qs...; ps = Float64[]) = QcGate(n, collect(Int, qs), collect(Float64, ps))
    n = g.name
    n == "id" && return QcGate[]
    n in ("h", "x", "z", "s", "sdg", "t", "tdg", "cz", "cx") && return [g]
    n == "y" && return [G("sdg", q[1]), G("x", q[1]), G("s", q[1])]
    n == "rz" && return qc_rz_named(q[1], p[1])
    n in ("u1", "p") && return qc_rz_named(q[1], p[1])
    n == "rx" && return vcat([G("h", q[1])], qc_rz_named(q[1], p[1]), [G("h", q[1])])
    n == "ry" && return vcat([G("sdg", q[1]), G("h", q[1])], qc_rz_named(q[1], p[1]), [G("h", q[1]), G("s", q[1])])
    n == "sx" && return [G("h", q[1]), G("s", q[1]), G("h", q[1])]
    n == "sxdg" && return [G("h", q[1]), G("sdg", q[1]), G("h", q[1])]
    n == "u2" && return qc_lower(G("u3", q[1]; ps = [π / 2, p[1], p[2]]))
    if n == "u3"
        θ, φ, λ = p
        return vcat(qc_rz_named(q[1], λ), qc_lower(G("ry", q[1]; ps = [θ])), qc_rz_named(q[1], φ))
    end
    a = q[1]; b = length(q) > 1 ? q[2] : -1
    L(gs...) = reduce(vcat, [qc_lower(x) for x in gs]; init = QcGate[])
    n == "cy" && return [G("sdg", b), G("cx", a, b), G("s", b)]
    n == "ch" && return L(G("h", b), G("sdg", b), G("cx", a, b), G("h", b), G("t", b), G("cx", a, b), G("t", b), G("h", b),
                          G("s", b), G("x", b), G("s", a))
    n == "swap" && return [G("cx", a, b), G("cx", b, a), G("cx", a, b)]
    n == "crz" && return L(G("rz", b; ps = [p[1] / 2]), G("cx", a, b), G("rz", b; ps = [-p[1] / 2]), G("cx", a, b))
    n == "cry" && return L(G("ry", b; ps = [p[1] / 2]), G("cx", a, b), G("ry", b; ps = [-p[1] / 2]), G("cx", a, b))
    n == "crx" && return L(G("u1", b; ps = [π / 2]), G("cx", a, b), G("u3", b; ps = [-p[1] / 2, 0, 0]), G("cx", a, b),
                           G("u3", b; ps = [p[1] / 2, -π / 2, 0]))
    n in ("cu1", "cp") && return L(G("u1", a; ps = [p[1] / 2]), G("cx", a, b), G("u1", b; ps = [-p[1] / 2]), G("cx", a, b),
                                   G("u1", b; ps = [p[1] / 2]))
    if n == "cu3"
        θ, φ, λ = p
        return L(G("u1", a; ps = [(λ + φ) / 2]), G("u1", b; ps = [(λ - φ) / 2]), G("cx", a, b), G("u3", b; ps = [-θ / 2, 0, -(φ + λ) / 2]),
                 G("cx", a, b), G("u3", b; ps = [θ / 2, φ, 0]))
    end
    n == "rzz" && return L(G("cx", a, b), G("u1", b; ps = [p[1]]), G("cx", a, b))
    if n == "ccx"
        c = q[3]
        return [G("h", c), G("cx", b, c), G("tdg", c), G("cx", a, c), G("t", c), G("cx", b, c), G("tdg", c), G("cx", a, c),
                G("t", b), G("t", c), G("h", c), G("cx", a, b), G("t", a), G("tdg", b), G("cx", a, b)]
    end
    n == "ccz" && return L(G("h", q[3]), G("ccx", q...), G("h", q[3]))
    n == "cswap" && return L(G("cx", q[3], q[2]), G("ccx", q...), G("cx", q[3], q[2]))
    throw(ApiError(400, "no lowering for $(n)"))
end
qc_compile_basis(c::QcCircuit) = QcCircuit(c.n, reduce(vcat, [qc_lower(g) for g in c.gates]; init = QcGate[]), c.qregs, c.cregs, c.measures, copy(c.warnings))

# ---------------------------------------------------------------- peephole optimizer
qc_isdiag1(g) = length(g.qubits) == 1 && (haskey(QC_DIAG_ANGLE, g.name) || g.name == "rz")
qc_angle(g) = g.name == "rz" ? g.params[1] : QC_DIAG_ANGLE[g.name]
qc_isdiag(g) = qc_isdiag1(g) || g.name == "cz"
"Do gates g and k commute (sufficient syntactic rules for the basis)?"
function qc_commute(g::QcGate, k::QcGate)
    isempty(intersect(g.qubits, k.qubits)) && return true
    qc_isdiag(g) && qc_isdiag(k) && return true
    for (a, b) in ((g, k), (k, g))
        if b.name == "cx"
            c, t = b.qubits
            qc_isdiag1(a) && a.qubits[1] == c && return true
            a.name == "x" && a.qubits[1] == t && return true
            a.name == "cz" && !(t in a.qubits) && return true
            if a.name == "cx"
                c2, t2 = a.qubits
                (c2 != t && t2 != c) && return true
            end
        end
    end
    g.name == "x" && k.name == "x" && return true
    false
end
qc_inverse_pair(a::QcGate, b::QcGate) =
    (a.name == b.name && a.name in ("h", "x", "z") && a.qubits == b.qubits) ||
    (a.name == "cz" && b.name == "cz" && sort(a.qubits) == sort(b.qubits)) ||
    (a.name == "cx" && b.name == "cx" && a.qubits == b.qubits)

"""Peephole: cancel adjacent inverses and merge diagonal rotations, looking back past commuting gates; then a
commutation-aware ASAP schedule (reduces depth).  Returns (circuit, log)."""
function qc_peephole(c::QcCircuit)
    gs = copy(c.gates); log = String[]
    changed = true; passes = 0
    while changed && passes < 50
        changed = false; passes += 1
        i = 1
        while i <= length(gs)
            g = gs[i]; done = false
            j = i - 1
            while j >= 1
                k = gs[j]
                if isempty(intersect(g.qubits, k.qubits))
                    j -= 1; continue
                end
                if qc_inverse_pair(g, k)
                    push!(log, "cancel $(k.name) $(join(k.qubits, ",")) · $(g.name)")
                    deleteat!(gs, i); deleteat!(gs, j); done = true; break
                elseif qc_isdiag1(g) && qc_isdiag1(k) && g.qubits == k.qubits
                    θ = qc_angle(k) + qc_angle(g)
                    new = filter(x -> !(x.name == "rz" && abs(qc_wrap(x.params[1])) < 1e-12), qc_rz_named(g.qubits[1], θ))
                    if length(new) >= 2          # e.g. s+t: nothing gained, keep looking further back
                        j -= 1; continue
                    end
                    push!(log, "merge $(k.name)+$(g.name) on q$(g.qubits[1]) -> $(isempty(new) ? "identity" : new[1].name)")
                    deleteat!(gs, i); deleteat!(gs, j)
                    isempty(new) || insert!(gs, j, new[1])
                    done = true; break
                elseif qc_commute(g, k)
                    j -= 1; continue
                else
                    break
                end
            end
            if done
                changed = true; i = max(1, i - 2)
            else
                i += 1
            end
        end
    end
    # commutation-aware ASAP schedule
    lay = zeros(Int, length(gs)); busy = Dict{Tuple{Int,Int},Bool}()
    for i in eachindex(gs)
        L = 1
        for j in 1:i-1
            (!isempty(intersect(gs[i].qubits, gs[j].qubits)) && !qc_commute(gs[i], gs[j])) && (L = max(L, lay[j] + 1))
        end
        while any(q -> get(busy, (L, q), false), gs[i].qubits); L += 1; end
        lay[i] = L
        for q in gs[i].qubits; busy[(L, q)] = true; end
    end
    p = sortperm(lay; alg = MergeSort)
    QcCircuit(c.n, gs[p], c.qregs, c.cregs, c.measures, copy(c.warnings)), log
end

"Plain ASAP depth (no commutation)."
function qc_depth(c::QcCircuit)
    t = zeros(Int, c.n)
    for g in c.gates
        L = maximum(t[q+1] for q in g.qubits) + 1
        for q in g.qubits; t[q+1] = L; end
    end
    maximum(t; init = 0)
end
function qc_counts(c::QcCircuit)
    d = Dict{String,Int}()
    for g in c.gates; d[g.name] = get(d, g.name, 0) + 1; end
    d
end
qc_tcount(c) = count(g -> g.name in ("t", "tdg"), c.gates)
qc_czcount(c) = count(g -> g.name in ("cz", "cx"), c.gates)

# ---------------------------------------------------------------- QASM emission
qc_fmt(x) = (k = x / (π / 4); abs(k - round(k)) < 1e-12 ? (r = round(Int, k); r == 0 ? "0" : r == 4 ? "pi" : r == -4 ? "-pi" :
             string(r < 0 ? "-" : "", abs(r) == 1 ? "" : string(abs(r), "*"), "pi/4")) : @sprintf("%.17g", x))
function qc_to_qasm(c::QcCircuit; header = String[])
    io = IOBuffer()
    println(io, "OPENQASM 2.0;")
    println(io, "include \"qelib1.inc\";")
    for h in header; println(io, "// ", h); end
    println(io, "qreg q[$(c.n)];")
    nm = isempty(c.measures) ? 0 : c.n
    nm > 0 && println(io, "creg c[$(nm)];")
    for g in c.gates
        qs = join(["q[$(q)]" for q in g.qubits], ",")
        if isempty(g.params)
            println(io, g.name, " ", qs, ";")
        else
            println(io, g.name, "(", join(qc_fmt.(g.params), ","), ") ", qs, ";")
        end
    end
    for (k, (q, _)) in enumerate(sort(unique(c.measures)))
        println(io, "measure q[$(q)] -> c[$(q)];")
    end
    String(take!(io))
end
qc_gate_dicts(c::QcCircuit) = [Dict("name" => g.name, "q" => g.qubits, "p" => g.params) for g in c.gates]
