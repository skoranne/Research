# PRAMATRA 4x4 Photonic QPU Web Engine
# Wraps the real MetaFD PRAMATRA compilers, 4x4 SABRE router, clocked MBQC controller (QPUClock),
# event-only quantum replay verifier, QPUQEC stabilizer/decoder engine, and TLSQPU Er3+:LiNbO3 physics
# so the web IDE and 4x4 PIC-ASIC animator are 100% live and mathematically exact.

module PramatraEngine

using LinearAlgebra, Printf, Random, Base64, JSON

const METAFD_ROOT = normpath(joinpath(@__DIR__, ".."))
const GUI_SERVER  = joinpath(METAFD_ROOT, "gui", "server")
const SRC_DIR     = joinpath(METAFD_ROOT, "src")

# ApiError type compatible with qc_qasm.jl / qpu44.jl / qpuopt.jl
if !isdefined(Main, :ApiError)
    @eval Main struct ApiError <: Exception
        status::Int
        msg::String
    end
end
const ApiError = Main.ApiError

# Idempotent loader into Main for MetaFD add-ons (keeps module identities single in Julia 1.13)
const _LOADED = Set{String}()
# MetaFD Studio (gui/serve.jl) loads these files itself: in one process with it, use its copies instead of replacing them
const _DEFINES = Dict("qc_qasm.jl" => :qc_parse, "qpu22.jl" => :QPU22, "oneway.jl" => :OneWay,
                      "qpuclock.jl" => :QPUClock, "qpuclock_qasm.jl" => :qasm_plan)
function _load_once(path::AbstractString)
    p = normpath(path)
    p in _LOADED && return nothing
    if haskey(_DEFINES, basename(p)) && isdefined(Main, _DEFINES[basename(p)])
        push!(_LOADED, p); return nothing
    end
    Base.include(Main, p)
    push!(_LOADED, p)
    nothing
end

# Wall-clock limits (s) that keep one web request short: the traced run, one more shot, all shots together.
const TRACE_SECONDS = Ref(8.0)
const SHOT_SECONDS  = Ref(2.0)
const SHOTS_SECONDS = Ref(5.0)
# Generated GDSII and project files; serve.jl offers the default directory for download.
const ASIC_OUT_DIR = Ref(normpath(joinpath(METAFD_ROOT, "..", "..", "pramatra_asic", "out", "studio")))

function init_modules!()
    # Ensure stdlib/JSON bindings expected in Main by qc_qasm.jl and MetaFD add-ons are present
    @eval Main using Printf, LinearAlgebra, Random, JSON
    # Order matters: qc_qasm -> qpu22 -> oneway -> qpuclock -> qpuclock_qasm -> qpuopt -> qpu44 -> pgocs -> ocs_cad -> qpuqec
    _load_once(joinpath(GUI_SERVER, "qc_qasm.jl"))
    for f in ("qpu22.jl", "oneway.jl", "qpuclock.jl", "qpuclock_qasm.jl",
              "qpuopt.jl", "qpu44.jl", "pgocs.jl", "ocs_cad.jl", "qpuqec.jl",
              "qpu_flow_algebra.jl", "qpu_reprog_cad.jl")
        _load_once(joinpath(SRC_DIR, f))
    end
    nothing
end

# ------------------------------------------------------------------ Curated 4x4 QASM Example Library
const EXAMPLES = [
    Dict(
        "id" => "bell",
        "name" => "Bell Pair (|00⟩ + |11⟩)/√2",
        "category" => "Entanglement",
        "qubits" => 2,
        "summary" => "Canonical 2-qubit maximally entangled pair: one H gate + one CX (heralded optical CZ link on 4×4).",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// Bell state on 2 sites of the 4x4 PRAMATRA PIC
qreg q[2];
creg c[2];
h q[0];
cx q[0],q[1];
measure q[0] -> c[0];
measure q[1] -> c[1];
"""
    ),
    Dict(
        "id" => "ghz4",
        "name" => "4-Qubit GHZ Star (|0000⟩ + |1111⟩)/√2",
        "category" => "Entanglement",
        "qubits" => 4,
        "summary" => "Spreads entanglement from a central inner site out to 3 nearest neighbors on the 4×4 PIC grid (0 SWAPs!).",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// 4-qubit GHZ star mapped to center + 3 neighbors on 4x4
qreg q[4];
creg c[4];
h q[0];
cx q[0],q[1];
cx q[0],q[2];
cx q[0],q[3];
measure q -> c;
"""
    ),
    Dict(
        "id" => "teleport",
        "name" => "Quantum Teleportation (Dynamic Feed-Forward)",
        "category" => "Dynamic Control",
        "qubits" => 3,
        "summary" => "Prepares |1⟩ on q[0], teleports across an entangled Bell link to q[2] using real-time classical if(c==1) FPGA feed-forward.",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// Dynamic teleportation of |1> from q[0] to q[2] via classical feed-forward
qreg q[3];
creg c0[1];
creg c1[1];
creg out[1];
x q[0];
h q[1];
cx q[1],q[2];
cx q[0],q[1];
h q[0];
measure q[0] -> c0[0];
measure q[1] -> c1[0];
if(c1==1) x q[2];
if(c0==1) z q[2];
measure q[2] -> out[0];
"""
    ),
    Dict(
        "id" => "grover2",
        "name" => "2-Qubit Grover Search (Marks |11⟩)",
        "category" => "Algorithms",
        "qubits" => 2,
        "summary" => "Single Grover iteration on 2 qubits with CZ phase oracle and diffusion operator — deterministically outputs 11.",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// 2-qubit Grover search marking |11> (deterministic 100% readout: 11)
qreg q[2];
creg c[2];
h q[0];
h q[1];
// Oracle marking |11>
cz q[0],q[1];
// Diffusion operator
h q[0];
h q[1];
x q[0];
x q[1];
cz q[0],q[1];
x q[0];
x q[1];
h q[0];
h q[1];
measure q -> c;
"""
    ),
    Dict(
        "id" => "code422",
        "name" => "[[4,2,2]] QEC Error-Detecting Code",
        "category" => "QEC on 4×4",
        "qubits" => 6,
        "summary" => "Encodes |00⟩_L = (|0000⟩+|1111⟩)/√2 on 4 data sites and extracts ZZZZ & XXXX stabilizers on 2 ancilla sites (6 sites on 4×4).",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// [[4,2,2]] QEC code: 4 data + ZZZZ check + XXXX check on 4x4 grid
qreg d[4];
qreg z[1];
qreg x[1];
creg c[6];
h d[0];
cx d[0],d[1];
cx d[0],d[2];
cx d[0],d[3];
// ZZZZ stabilizer check
cx d[0],z[0];
cx d[1],z[0];
cx d[2],z[0];
cx d[3],z[0];
// XXXX stabilizer check
h x[0];
cx x[0],d[0];
cx x[0],d[1];
cx x[0],d[2];
cx x[0],d[3];
h x[0];
measure d[0] -> c[0];
measure d[1] -> c[1];
measure d[2] -> c[2];
measure d[3] -> c[3];
measure z[0] -> c[4];
measure x[0] -> c[5];
"""
    ),
    Dict(
        "id" => "steane713",
        "name" => "Steane [[7,1,3]] QEC Round (13/16 Sites)",
        "category" => "QEC on 4×4",
        "qubits" => 13,
        "summary" => "Full distance-3 CSS error-correcting code (7 data + 3 X-check + 3 Z-check = 13 lanes) fitting natively on ONE 4×4 PRAMATRA chip!",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// Steane [[7,1,3]] QEC stabilizer check round (13 of 16 sites on 4x4 PIC!)
// Data d[0..6], Z-ancillas az[0..2] (detect X errors), X-ancillas ax[0..2] (detect Z errors)
qreg d[7];
qreg az[3];
qreg ax[3];
creg syn[6];
// Prepare Steane |0>_L logical state
h d[0]; h d[1]; h d[3];
cx d[0],d[2]; cx d[0],d[4]; cx d[0],d[6];
cx d[1],d[2]; cx d[1],d[5]; cx d[1],d[6];
cx d[3],d[4]; cx d[3],d[5]; cx d[3],d[6];
// Z-stabilizer syndrome extraction (Hamming parity rows)
cx d[0],az[0]; cx d[2],az[0]; cx d[4],az[0]; cx d[6],az[0];
cx d[1],az[1]; cx d[2],az[1]; cx d[5],az[1]; cx d[6],az[1];
cx d[3],az[2]; cx d[4],az[2]; cx d[5],az[2]; cx d[6],az[2];
// X-stabilizer syndrome extraction
h ax[0]; h ax[1]; h ax[2];
cx ax[0],d[0]; cx ax[0],d[2]; cx ax[0],d[4]; cx ax[0],d[6];
cx ax[1],d[1]; cx ax[1],d[2]; cx ax[1],d[5]; cx ax[1],d[6];
cx ax[2],d[3]; cx ax[2],d[4]; cx ax[2],d[5]; cx ax[2],d[6];
h ax[0]; h ax[1]; h ax[2];
measure az[0] -> syn[0];
measure az[1] -> syn[1];
measure az[2] -> syn[2];
measure ax[0] -> syn[3];
measure ax[1] -> syn[4];
measure ax[2] -> syn[5];
"""
    ),
    Dict(
        "id" => "qpe_third",
        "name" => "4-Bit Phase Estimation (φ = 1/3)",
        "category" => "Algorithms",
        "qubits" => 5,
        "summary" => "Estimates eigenphase 1/3 on 4 counting qubits + 1 target via controlled-U1 and inverse QFT (peaks at 0101=5 and 0110=6).",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// Phase estimation of phi = 1/3 (4 counting bits -> peaks at 5=0101 and 6=0110)
qreg a[4];
qreg t[1];
creg c[4];
x t[0];
h a;
cu1(2*pi/3) a[0],t[0];
cu1(4*pi/3) a[1],t[0];
cu1(8*pi/3) a[2],t[0];
cu1(16*pi/3) a[3],t[0];
h a[3];
cu1(-pi/2) a[2],a[3];
h a[2];
cu1(-pi/4) a[1],a[3];
cu1(-pi/2) a[1],a[2];
h a[1];
cu1(-pi/8) a[0],a[3];
cu1(-pi/4) a[0],a[2];
cu1(-pi/2) a[0],a[1];
h a[0];
measure a[0] -> c[3];
measure a[1] -> c[2];
measure a[2] -> c[1];
measure a[3] -> c[0];
"""
    ),
    Dict(
        "id" => "shor15",
        "name" => "Shor's Algorithm (Factor 15 = 3×5)",
        "category" => "Algorithms",
        "qubits" => 5,
        "summary" => "Semi-classical order finding of 7 mod 15 with mid-circuit reset, cswap, and classical phase feed-forward — shows massive transpiler compression!",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// Shor's algorithm for N=15 (order of 7 mod 15 = 4) with dynamic reset & feed-forward
qreg q[1];
qreg y[4];
creg c0[1];
creg c1[1];
creg c2[1];
x y[0];
h q[0];
h q[0];
measure q[0] -> c0[0];
reset q[0];
h q[0];
cswap q[0],y[0],y[2];
cswap q[0],y[1],y[3];
if(c0==1) u1(-pi/2) q[0];
h q[0];
measure q[0] -> c1[0];
reset q[0];
h q[0];
cswap q[0],y[0],y[1];
cswap q[0],y[1],y[2];
cswap q[0],y[2],y[3];
cx q[0],y[0];
cx q[0],y[1];
cx q[0],y[2];
cx q[0],y[3];
if(c0==1) u1(-pi/4) q[0];
if(c1==1) u1(-pi/2) q[0];
h q[0];
measure q[0] -> c2[0];
"""
    ),
]

# ------------------------------------------------------------------ Helpers
_site_xy(s::Int) = (s ÷ 4, s % 4)
_is_inner(s::Int) = (r = s ÷ 4; c = s % 4; 0 < r < 3 && 0 < c < 3)
_adj4(a::Int, b::Int) = abs(a ÷ 4 - b ÷ 4) + abs(a % 4 - b % 4) == 1
_bits_msb(v::AbstractVector{<:Integer}) = join(reverse(v))

function _format_cond(cond, val, cregs)
    cond === nothing && return ""
    off = 0
    for (nm, sz) in cregs
        if off == cond[1] && sz == cond[2]
            return "if($(nm)==$(val))"
        end
        off += sz
    end
    "if(c==$(val))"
end

function _parse_ast_summary(src::AbstractString; maxq::Int = 16)
    raw = Any[]
    c = Main.qc_parse(src; maxq = maxq, ops = raw)
    any(w -> occursin("opaque", w), c.warnings) && throw(ApiError(400, "opaque gates are not supported"))
    c.n >= 1 || throw(ApiError(400, "QASM program declares 0 qubits"))
    c.n <= maxq || throw(ApiError(400, "$(c.n) qubits exceed the 4×4 PRAMATRA chip capacity ($(maxq) sites)"))

    ast = Dict{String,Any}[]
    n1 = 0; n2 = 0; n3 = 0; nm = 0; nr = 0; nif = 0
    dynamic = false
    measured_set = Set{Int}()
    for (idx, o) in enumerate(raw)
        kind = o[1]
        cond = o[end - 1]
        val  = BigInt(o[end])
        cstr = _format_cond(cond, val, c.cregs)
        !isempty(cstr) && (nif += 1; dynamic = true)
        if kind == "gate"
            g = c.gates[o[2]]
            lq = length(g.qubits)
            lq == 1 ? (n1 += 1) : lq == 2 ? (n2 += 1) : (n3 += 1)
            any(q -> q in measured_set, g.qubits) && (dynamic = true)
            push!(ast, Dict(
                "idx" => idx, "kind" => "gate", "name" => g.name,
                "qubits" => g.qubits, "params" => round.(g.params; digits = 5),
                "cond" => cstr
            ))
        elseif kind == "measure"
            nm += 1; q = Int(o[2]); cb = Int(o[3])
            push!(measured_set, q)
            push!(ast, Dict("idx" => idx, "kind" => "measure", "name" => "measure",
                            "qubits" => [q], "cbit" => cb, "params" => Float64[], "cond" => cstr))
        else # reset
            nr += 1; dynamic = true; q = Int(o[2])
            push!(ast, Dict("idx" => idx, "kind" => "reset", "name" => "reset",
                            "qubits" => [q], "params" => Float64[], "cond" => cstr))
        end
    end
    nc = sum(Int[r[2] for r in c.cregs]; init = 0)
    (circuit = c, raw = raw, ast = ast, n_qubits = c.n, n_cbits = nc, dynamic = dynamic,
     counts = Dict("total" => length(ast), "one_q" => n1, "two_q" => n2, "multi_q" => n3,
                   "measures" => nm, "resets" => nr, "ifs" => nif))
end

"""Traceable SABRE-style 4x4 grid placement & routing (exact same algorithm as qpu44.jl `route_qasm_opt`,
augmented to record initial placement, every SWAP edge, and edge-utilization heatmap)."""
function _route_4x4_detailed(src::AbstractString; topology::String = "grid4x4", cancel::Bool = true)
    g = Main.Grid(4, 4)
    raw = Any[]; c = Main.qc_parse(src; maxq = 16, ops = raw); n = c.n
    ops = Main.QOP[]
    for o in raw
        x = (kind = o[1], g = nothing, q = o[1] == "gate" ? -1 : Int(o[2]),
             c = o[1] == "measure" ? Int(o[3]) : -1, cond = o[end - 1], val = BigInt(o[end]))
        o[1] == "gate" || (push!(ops, x); continue)
        for l in Main.qc_lower(c.gates[o[2]])
            push!(ops, (; x..., g = l))
        end
    end

    dist(a, b) = abs(a ÷ 4 - b ÷ 4) + abs(a % 4 - b % 4)
    w = zeros(Int, n, n)
    for o in ops
        if o.kind == "gate" && length(o.g.qubits) == 2
            a, b = o.g.qubits .+ 1; w[a, b] += 1; w[b, a] += 1
        end
    end
    function place_from(mid)
        pos = fill(-1, n); free = Set(0:15)
        for q in sortperm([-sum(w[i, :]) for i in 1:n]; alg = MergeSort)
            cost(s) = sum(w[q, j] * dist(s, pos[j]) for j in 1:n if pos[j] >= 0; init = 0) * 100 + dist(s, mid)
            s = argmin(cost, collect(free)); pos[q] = s; delete!(free, s)
        end
        pos
    end

    if topology == "pgocs"
        # Palomar PG-OCS all-to-all optical crossbar: 0 SWAPs needed! Still place qubits compactly around center.
        init_pos = place_from(5)
        out = Main.QOP[]
        edge_counts = Dict{Tuple{Int,Int},Int}()
        for o in ops
            if o.kind != "gate"
                push!(out, (; o..., q = init_pos[o.q + 1]))
            else
                qs = [init_pos[x + 1] for x in o.g.qubits]
                if length(qs) == 2
                    e = (min(qs[1], qs[2]), max(qs[1], qs[2]))
                    edge_counts[e] = get(edge_counts, e, 0) + 1
                end
                push!(out, (; o..., g = Main.QcGate(o.g.name, qs, o.g.params)))
            end
        end
        c2 = (; qregs = [("s", 0, 16)], cregs = c.cregs)
        qasm_out = Main.qo_write(out, c2)
        edges_json = [Dict("u" => u, "v" => v, "count" => cnt, "neighbor" => _adj4(u, v))
                      for ((u, v), cnt) in sort(collect(edge_counts); by = x -> (-x[2], x[1]))]
        return (qasm = qasm_out, init_place = init_pos, final_place = copy(init_pos),
                swaps = 0, swap_log = Dict{String,Any}[], two_qubit = Main.qo_links(out),
                edge_loads = edges_json)
    end

    # Nearest-neighbor 4x4 grid with SABRE lookahead routing (mirrors route_qasm_opt)
    starts = [Main.greedy_place(ops, n, g), place_from(5), place_from(6), place_from(9)]
    two_idx = [i for (i, o) in enumerate(ops) if o.kind == "gate" && length(o.g.qubits) == 2]

    function run_from(init_pos)
        pos = copy(init_pos); out = Main.QOP[]; swaps = 0; tptr = 1
        swap_log = Dict{String,Any}[]
        for (idx, o) in enumerate(ops)
            if o.kind != "gate"
                push!(out, (; o..., q = pos[o.q + 1]))
                continue
            end
            q = o.g.qubits
            if length(q) == 2
                while tptr <= length(two_idx) && two_idx[tptr] <= idx; tptr += 1; end
                fut = two_idx[tptr:min(length(two_idx), tptr + 7)]
                hops = 0
                while !_adj4(pos[q[1] + 1], pos[q[2] + 1])
                    (hops += 1) > 16 && error("4x4 router stuck")
                    p1, p2 = pos[q[1] + 1], pos[q[2] + 1]; cur_d = dist(p1, p2)
                    best_sc = (typemax(Int), typemax(Int))
                    best_mv = (p1, Main.step_to(g, p1, p2), 1)
                    for (side, u, other) in ((1, p1, p2), (2, p2, p1))
                        for v in 0:15
                            _adj4(u, v) && dist(v, other) < cur_d || continue
                            k = findfirst(==(v), pos); pos[q[side] + 1] = v; k === nothing || (pos[k] = u)
                            sc = 0
                            for (wi, fi) in enumerate(fut)
                                fq = ops[fi].g.qubits; sc += (9 - wi) * dist(pos[fq[1] + 1], pos[fq[2] + 1])
                            end
                            pos[q[side] + 1] = u; k === nothing || (pos[k] = v)
                            key_ = (sc, dist(v, 5))
                            key_ < best_sc && ((best_sc, best_mv) = (key_, (u, v, side)))
                        end
                    end
                    ua, ub, side = best_mv
                    for (p_, q_) in ((ua, ub), (ub, ua), (ua, ub))
                        push!(out, Main.qo_gate("cx", p_, q_; like = o))
                    end
                    swaps += 1
                    displaced = findfirst(==(ub), pos)
                    push!(swap_log, Dict(
                        "swap_idx" => swaps, "op_idx" => idx,
                        "from_site" => ua, "to_site" => ub,
                        "moved_qubit" => q[side],
                        "displaced_qubit" => displaced === nothing ? nothing : displaced - 1
                    ))
                    pos[q[side] + 1] = ub
                    displaced !== nothing && (pos[displaced] = ua)
                end
            end
            push!(out, (; o..., g = Main.QcGate(o.g.name, [pos[x + 1] for x in q], o.g.params)))
        end
        cancel && (out = Main.qo_cancel(out))
        (out = out, init_pos = init_pos, final_pos = pos, swaps = swaps,
         swap_log = swap_log, two_qubit = Main.qo_links(out))
    end

    best = run_from(starts[1])
    for st in starts[2:end]
        cand = run_from(st)
        cand.two_qubit < best.two_qubit && (best = cand)
    end
    edge_counts = Dict{Tuple{Int,Int},Int}()
    for o in best.out
        if o.kind == "gate" && length(o.g.qubits) == 2
            u, v = o.g.qubits[1], o.g.qubits[2]
            e = (min(u, v), max(u, v))
            edge_counts[e] = get(edge_counts, e, 0) + 1
        end
    end
    c2 = (; qregs = [("s", 0, 16)], cregs = c.cregs)
    edges_json = [Dict("u" => u, "v" => v, "count" => cnt, "neighbor" => _adj4(u, v))
                  for ((u, v), cnt) in sort(collect(edge_counts); by = x -> (-x[2], x[1]))]
    (qasm = Main.qo_write(best.out, c2), init_place = best.init_pos, final_place = best.final_pos,
     swaps = best.swaps, swap_log = best.swap_log, two_qubit = best.two_qubit,
     edge_loads = edges_json)
end

"Classify a QPUClock Event into its operational-semantics phase: INIT, PROCESS, READOUT, or QEC."
function _event_phase(etype::UInt8, is_qec_circuit::Bool, ancilla_sites::Set{Int}, lane::Int)
    QC = Main.QPUClock
    if etype == QC.NODE || etype == QC.BOND
        return "INIT"
    elseif etype == QC.READZ || etype == QC.CLICKZ || etype == QC.BIT
        return (is_qec_circuit && (lane in ancilla_sites)) ? "QEC" : "READOUT"
    else
        return "PROCESS"
    end
end

function _describe_event(e)
    QC = Main.QPUClock
    ph = @sprintf("%.4f rad (DAC 0x%04X)", e.phase, e.dac)
    l1 = e.lane == QC.NONE ? "-" : "s$(e.lane)"
    l2 = e.lane2 == QC.NONE ? "-" : "s$(e.lane2)"
    if e.type == QC.NODE
        return "Init resource node #$(e.node) ($(e.try_) ph) → site $(l1)"
    elseif e.type == QC.BOND
        return "Bond guarded leaf #$(e.node) to parent #$(e.node2) on $(l1)"
    elseif e.type == QC.LINK
        return "Link try #$(e.try_): $(l1)(#$(e.node)) ↔ $(l2)(#$(e.node2)) in LinkTile $(e.tile)"
    elseif e.type == QC.HERALD
        if e.result == 127
            return "Herald LOST photon on $(l1)↔$(l2) (leaf cut off safely)"
        end
        ok = e.result >= 128
        return "Herald $(l1)↔$(l2): pattern $(e.result & 0x7f) → $(ok ? "CZ LINKED!" : "fail, retry")"
    elseif e.type == QC.PHASE
        return "Set ReadTile $(e.tile) EO/thermal phase $(ph) for $(l1) (#$(e.node))"
    elseif e.type == QC.READ
        return "Teleport photon #$(e.node) into ReadTile $(e.tile) at $(ph)"
    elseif e.type == QC.CLICK
        return "SNSPD click=$(e.result) on ReadTile $(e.tile) → update Pauli frame X($(l1))"
    elseif e.type == QC.READZ
        return "Route photon #$(e.node) on $(l1) directly to Z-basis SNSPD bank"
    elseif e.type == QC.CLICKZ
        return "Z-basis SNSPD click=$(e.result) on $(l1) (#$(e.node))"
    elseif e.type == QC.SPARE
        return "Read $(e.try_) spare photons of #$(e.node) on $(l1) → parity $(e.result)"
    elseif e.type == QC.GONE
        return "Cut broken leaf #$(e.node) ($(e.try_) photons lost) on $(l1)"
    else # BIT
        cb = e.node2 > 0 ? " → c[$(e.node2 - 1)]" : ""
        return "Logical bit $(l1) = $(e.result) (click ⊕ Pauli-X)$(cb)"
    end
end

"Exact statevector readout distribution for small static circuits (n <= 12)."
function _exact_ref(c, raw, n_cbits)
    c.n <= 12 || return nothing
    # Only run pure statevector if there are no resets, no mid-circuit ifs, and no gates after measurements
    measured = Set{Int}()
    meas_map = Tuple{Int,Int}[]
    for o in raw
        o[end - 1] !== nothing && return nothing
        if o[1] == "reset"
            return nothing
        elseif o[1] == "measure"
            push!(measured, Int(o[2]))
            push!(meas_map, (Int(o[2]), Int(o[3])))
        elseif o[1] == "gate"
            g = c.gates[o[2]]
            any(q -> q in measured, g.qubits) && return nothing
        end
    end
    psi = Main.qc_statevector(c)
    probs = Dict{String,Float64}()
    n = c.n
    if n_cbits > 0 && !isempty(meas_map)
        # Map each basis state i to its classical bitstring (MSB-first, matching _bits_msb)
        for i in 0:(length(psi) - 1)
            p = abs2(psi[i + 1])
            p < 1e-12 && continue
            cb = zeros(Int, n_cbits)
            for (q, cidx) in meas_map
                cb[cidx + 1] = (i >> q) & 1
            end
            bs = _bits_msb(cb)
            probs[bs] = get(probs, bs, 0.0) + p
        end
    else
        for i in 0:(length(psi) - 1)
            p = abs2(psi[i + 1])
            p < 1e-12 && continue
            bs = join([((i >> q) & 1) for q in (n - 1):-1:0])
            probs[bs] = get(probs, bs, 0.0) + p
        end
    end
    sort!(collect(probs); by = x -> (-x[2], x[1]))
end

# ------------------------------------------------------------------ Full 7-Stage Pipeline (Native 4x4 & Scale-Out 64Q Cluster)
function pramatra_compile_and_run(req::AbstractDict)
    init_modules!()
    src        = string(get(req, "qasm", ""))
    isempty(strip(src)) && throw(ApiError(400, "Empty OpenQASM 2.0 input"))
    scale_mode = string(get(req, "scale_mode", "native_4x4"))
    scale_mode in ("native_4x4", "cluster_64") || throw(ApiError(400, "scale_mode must be 'native_4x4' or 'cluster_64'"))
    is_64 = (scale_mode == "cluster_64")
    max_sites = is_64 ? 64 : 16
    n_chiplets = is_64 ? 4 : 1

    default_topo = is_64 ? "dk_pgocs" : "grid4x4"
    topology = string(get(req, "topology", default_topo))
    valid_topos = is_64 ? ("torus_2x2", "dk_pgocs", "pgocs") : ("grid4x4", "pgocs")
    topology in valid_topos || throw(ApiError(400, "invalid topology '$(topology)' for $(scale_mode)"))
    do_opt   = Bool(get(req, "optimize", true))
    fusion   = string(get(req, "fusion", "direct50"))
    fusion in ("direct50", "guarded50", "boosted75") || throw(ApiError(400, "fusion must be 'direct50', 'guarded50', or 'boosted75'"))
    M        = clamp(round(Int, Float64(get(req, "phase_grid", 65536))), 0, 65536)
    (M == 0 || (M >= 8 && M % 4 == 0)) || throw(ApiError(400, "phase_grid must be 0 or a multiple of 4 in [8, 65536]"))
    loss_pct = clamp(Float64(get(req, "loss_pct", 0.0)), 0.0, 10.0)
    shots    = clamp(round(Int, Float64(get(req, "shots", 256))), 1, 2000)
    seed     = clamp(round(Int, Float64(get(req, "seed", 1))), 1, 10^8)

    # ---- STAGE 1: Parse QASM -> AST ----
    s1 = _parse_ast_summary(src; maxq = max_sites)
    exact_ref = _exact_ref(s1.circuit, s1.raw, s1.n_cbits)

    # ---- STAGE 2: Optimize / Transpile (qpuopt.jl) ----
    if do_opt
        opt_res = Main.qasm_optimize(src; maxq = max_sites)
        qasm_stage2 = opt_res.qasm
        opt_info = opt_res.info
    else
        qasm_stage2 = src
        raw2 = Any[]; c2 = Main.qc_parse(src; maxq = max_sites, ops = raw2)
        n2q = sum(o -> o[1] != "gate" ? 0 : count(g -> length(g.qubits) == 2, Main.qc_lower(c2.gates[o[2]])), raw2; init = 0)
        opt_info = (two_qubit_before = n2q, two_qubit_after = n2q, states = 0)
    end
    s2_ast = _parse_ast_summary(qasm_stage2; maxq = max_sites)

    # ---- STAGE 3: Physical Placement & Routing (Native 4x4 vs 4x(4x4)=64Q Cluster) ----
    if is_64
        rt64 = _route_64_detailed(qasm_stage2; topology = topology, cancel = do_opt)
        qasm_routed = rt64.qasm
        init_place = rt64.init_place; final_place = rt64.final_place
        swaps = rt64.swaps; swap_log = rt64.swap_log; two_q_routed = rt64.two_qubit
        edge_loads = rt64.edge_loads; n_violations = rt64.violations
        intra_links = rt64.intra_links; seam_links = rt64.seam_links
    else
        rt = _route_4x4_detailed(qasm_stage2; topology = topology, cancel = do_opt)
        qasm_routed = rt.qasm
        init_place = rt.init_place; final_place = rt.final_place
        swaps = rt.swaps; swap_log = rt.swap_log; two_q_routed = rt.two_qubit
        edge_loads = rt.edge_loads; n_violations = -1
        intra_links = rt.two_qubit; seam_links = 0
    end

    # ---- STAGE 4: Lower to Native PRAMATRA MBQC Plan (qpuclock_qasm.jl) ----
    pl = Main.qasm_plan(qasm_routed; maxq = max_sites, reorder = true)
    if !is_64
        g4 = Main.Grid(4, 4)
        n_violations = topology == "grid4x4" ? length(Main.grid_violations(pl, g4)) : 0
    end
    lw = Main.QPUClock.live_width(pl)

    mbqc_ops = Dict{String,Any}[]
    n_u = 0; n_cz = 0; n_meas = 0; n_rst = 0
    for (k, op) in enumerate(pl.ops)
        s_a = op.q - 1
        s_b = op.r > 0 ? op.r - 1 : -1
        euler_angles = Float64[]
        native_desc = ""
        if op.kind === :u
            n_u += 1
            a, b, c_ = Main.OneWay.euler(op.U)
            euler_angles = round.([a, b, c_]; digits = 4)
            native_desc = @sprintf("H·Z(%.3f)·H·Z(%.3f) [Euler α=%.3f, β=%.3f, γ=%.3f]", c_, b, a, b, c_)
        elseif op.kind === :cz
            n_cz += 1
            seam_tag = (is_64 && (s_a ÷ 16 != s_b ÷ 16)) ? " [INTER-CHIPLET SEAM C$(s_a÷16)↔C$(s_b÷16)]" : ""
            native_desc = "Heralded Optical CZ Link s$(s_a) ↔ s$(s_b)$(seam_tag)"
        elseif op.kind === :measure
            n_meas += 1
            native_desc = "Z-Basis SNSPD Readout s$(s_a) → c[$(op.cb - 1)]"
        elseif op.kind === :reset
            n_rst += 1
            native_desc = "Photonic Site Reset s$(s_a) → |0⟩"
        end
        push!(mbqc_ops, Dict(
            "idx" => k, "kind" => string(op.kind),
            "site" => s_a, "site2" => s_b,
            "xy" => collect(is_64 ? _macro_xy(s_a) : _site_xy(s_a)),
            "xy2" => s_b >= 0 ? collect(is_64 ? _macro_xy(s_b) : _site_xy(s_b)) : Int[],
            "euler" => euler_angles,
            "cb" => op.cb > 0 ? op.cb - 1 : -1,
            "has_cond" => !isempty(op.cond),
            "cond_val" => Int(op.val),
            "flushes" => [q - 1 for q in pl.flush[k]],
            "ends" => [q - 1 for q in pl.ends[k]],
            "desc" => native_desc
        ))
    end

    # ---- STAGE 5: Clocked PIC Control-Logic Microcode + Independent Verification ----
    QC = Main.QPUClock
    OW = Main.OneWay
    n_ltiles = is_64 ? 96 : 24
    n_rtiles = is_64 ? 64 : 16
    if fusion == "boosted75"
        clk = QC.boosted_guarded(; spare = 5, leaf = 3, merges = 1, links = n_ltiles, reads = n_rtiles)
        tiles = OW.boosted_tiles()
    elseif fusion == "guarded50"
        clk = QC.guarded(; spare = 6, leaf = 3, links = n_ltiles, reads = n_rtiles)
        tiles = OW.ideal_tiles()
    else
        clk = QC.Clock(; MHz = 1000.0, detect = 4, settle = 3, route = 1, links = n_ltiles, reads = n_rtiles, spare = 20, leaf = 0)
        tiles = OW.ideal_tiles()
    end
    noise = QC.Noise(; loss = loss_pct / 100.0)

    # Trace one valid run (retry seed on loss/shortage up to 20 tries just like hardware heralding)
    run_seed = seed
    tr = QC.run_clocked(pl, tiles; clock = clk, M = M, seed = run_seed, trace = true, noise = noise, limit = TRACE_SECONDS[])
    tries_used = 1
    while !tr.stats.ok && tries_used < 20
        run_seed += 1; tries_used += 1
        tr = QC.run_clocked(pl, tiles; clock = clk, M = M, seed = run_seed, trace = true, noise = noise, limit = TRACE_SECONDS[])
    end
    st = tr.stats

    # Independent hardware rule check & event-only quantum replay!
    broken_rules = QC.check_events(tr.events, clk)
    replay_ok = false
    replay_err = ""
    replayed_prob = exp(tr.logp)
    try
        if st.ok
            rp = QC.replay(tr.events, tiles)
            replayed_prob = exp(rp.logp)
            replay_ok = abs(rp.logp - tr.logp) < 1e-5
            replay_ok || (replay_err = "logp mismatch: $(rp.logp) vs $(tr.logp)")
        else
            replay_err = "Traced shot had heralded photon loss (discarded as expected at $(loss_pct)% loss)"
        end
    catch e
        replay_ok = false
        replay_err = first(sprint(showerror, e), 240)
    end

    # Binary .qpue & .tsv export
    meta_json = JSON.json(Dict(
        "scale_mode" => scale_mode, "topology" => topology, "fusion" => fusion, "qubits" => s1.n_qubits,
        "M" => M, "seed" => run_seed, "swaps" => swaps, "logp" => tr.logp
    ))
    io_bin = IOBuffer(); QC.write_events(io_bin, tr.events, max_sites, clk; meta = meta_json); qpue_b64 = base64encode(take!(io_bin))
    io_tsv = IOBuffer(); QC.write_tsv(io_tsv, tr.events, max_sites, clk; meta = meta_json); tsv_str = String(take!(io_tsv))

    # Detect QEC ancilla registers by name (z, x, az, ax, m) for semantic phase tagging
    ancilla_sites = Set{Int}()
    for (rname, roff, rsz) in s1.circuit.qregs
        if lowercase(rname) in ("z", "x", "az", "ax", "anc", "syn", "m")
            for k in 0:(rsz - 1)
                idx = roff + k + 1
                idx <= length(init_place) && push!(ancilla_sites, init_place[idx])
            end
        end
    end
    is_qec_circuit = !isempty(ancilla_sites)

    max_ev = min(length(tr.events), 6000)
    events_json = Vector{Dict{String,Any}}(undef, max_ev)
    for i in 1:max_ev
        e = tr.events[i]
        l1 = e.lane == QC.NONE ? -1 : Int(e.lane)
        l2 = e.lane2 == QC.NONE ? -1 : Int(e.lane2)
        tl = e.tile == QC.NONE ? -1 : Int(e.tile)
        events_json[i] = Dict(
            "idx" => i,
            "cycle" => Int(e.cycle),
            "time_ns" => round(1000.0 * e.cycle / clk.MHz; digits = 2),
            "type" => QC.EVENT_NAMES[e.type],
            "phase_tag" => _event_phase(e.type, is_qec_circuit, ancilla_sites, l1),
            "lane" => l1, "lane2" => l2,
            "node" => Int(e.node), "node2" => Int(e.node2),
            "tile" => tl, "try" => Int(e.try_),
            "phase_rad" => round(e.phase; digits = 5),
            "dac" => Int(e.dac),
            "dac_hex" => @sprintf("0x%04X", e.dac),
            "result" => Int(e.result),
            "step" => Int(e.step),
            "desc" => _describe_event(e)
        )
    end

    # ---- STAGE 6: Parallel Multi-Shot Execution + Exact Reference Comparison ----
    has_cregs = pl.nc > 0
    final_q_sites = final_place .+ 1 # 1-based physical site for each logical qubit
    extract_word(r) = has_cregs ? _bits_msb(r.cbits) : _bits_msb([r.bits[s] for s in final_q_sites])
    traced_word = extract_word(tr)

    counts = Dict{String,Int}()
    kept_shots = 0
    discarded_shots = 0
    t0 = time()
    # Multi-threaded shot sampling, capped at SHOTS_SECONDS
    batch = min(shots, 2000)
    results_w = Vector{Union{Nothing,String}}(undef, batch)
    Threads.@threads for k in 1:batch
        if time() - t0 > SHOTS_SECONDS[]
            results_w[k] = nothing
            continue
        end
        rk = QC.run_clocked(pl, tiles; clock = clk, M = M, seed = seed + 1000 + k, trace = false, noise = noise, limit = SHOT_SECONDS[])
        results_w[k] = rk.stats.ok ? extract_word(rk) : ""
    end
    for w in results_w
        w === nothing && continue
        if isempty(w)
            discarded_shots += 1
        else
            kept_shots += 1
            counts[w] = get(counts, w, 0) + 1
        end
    end
    sorted_counts = first(sort!(collect(counts); by = x -> (-x[2], x[1])), 32)
    denom = max(kept_shots, 1)
    hist_json = [Dict("bits" => k, "count" => v, "prob" => round(v / denom; digits = 5)) for (k, v) in sorted_counts]

    # TVD vs exact statevector reference
    tvd = nothing
    exact_json = nothing
    if exact_ref !== nothing
        exact_dict = Dict(k => p for (k, p) in exact_ref)
        all_keys = union(keys(exact_dict), keys(counts))
        tvd = round(0.5 * sum(abs(get(exact_dict, k, 0.0) - get(counts, k, 0) / denom) for k in all_keys); digits = 5)
        exact_json = [Dict("bits" => k, "prob" => round(p; digits = 5)) for (k, p) in first(exact_ref, 32)]
    end

    # Active physical sites & inner-site loss budgets
    active_sites = sort!(unique(vcat(init_place, final_place)))
    inner_used = filter(s -> _is_inner(s % 16), active_sites)
    has_inner = !isempty(inner_used)
    per_chiplet = [count(s -> (s ÷ 16) == ch, active_sites) for ch in 0:(n_chiplets - 1)]
    loss_comp = [
        begin
            lb_link = Main.loss_budget_arch(arch; role = :link, inner_site = has_inner)
            lb_read = Main.loss_budget_arch(arch; role = :read, inner_site = has_inner)
            Dict("arch" => string(arch), "label" => lbl,
                 "link_loss_pct" => round(100 * lb_link.total; digits = 2),
                 "read_loss_pct" => round(100 * lb_read.total; digits = 2),
                 "top_parts" => [Dict("name" => k, "pct" => round(100 * v; digits = 2)) for (k, v) in first(lb_link.parts, 4)])
        end
        for (arch, lbl) in (
            (:grid_today,   "4×4 Grid Today (1310 nm, arXiv 2404.17570)"),
            (:pgocs_target, "PRAMATRA v2 PG-OCS (4-stage WINC + wg-SNSPD)"),
            (:pgocs_sin,    "PRAMATRA v2 All-On-Chip Si₃N₄ Spiral Delay"),
            (:proto_810nm,  "Benchtop <\$20k 810 nm Si₃N₄ + Room-T Si-SPAD")
        )
    ]

    # Logical qubit labels (e.g., d[0], z[0], q[0]) for the 4x4 chip site overlay!
    qlabels = String[]
    for (rname, _roff, rsz) in s1.circuit.qregs
        for k in 0:(rsz - 1)
            push!(qlabels, "$(rname)[$(k)]")
        end
    end

    Dict(
        "ok" => true,
        "scale_mode" => scale_mode,
        "n_chiplets" => n_chiplets,
        "n_sites" => max_sites,
        "qlabels" => qlabels,
        "ancilla_sites" => sort!(collect(ancilla_sites)),
        "is_qec_circuit" => is_qec_circuit,
        "stage1_parse" => Dict(
            "n_qubits" => s1.n_qubits, "n_cbits" => s1.n_cbits,
            "qregs" => [Dict("name" => r[1], "offset" => r[2], "size" => r[3]) for r in s1.circuit.qregs],
            "cregs" => [Dict("name" => r[1], "size" => r[2]) for r in s1.circuit.cregs],
            "dynamic" => s1.dynamic, "warnings" => s1.circuit.warnings,
            "counts" => s1.counts, "ast" => first(s1.ast, 400)
        ),
        "stage2_transpile" => Dict(
            "enabled" => do_opt,
            "two_qubit_before" => opt_info.two_qubit_before,
            "two_qubit_after" => opt_info.two_qubit_after,
            "reduction_pct" => opt_info.two_qubit_before > 0 ?
                round(100.0 * (opt_info.two_qubit_before - opt_info.two_qubit_after) / opt_info.two_qubit_before; digits = 1) : 0.0,
            "states_explored" => opt_info.states,
            "qasm_opt" => qasm_stage2,
            "counts" => s2_ast.counts,
            "passes" => do_opt ? [
                "1. Macro decomposition (cswap/swap/ccz → cx/ccx)",
                "2. Exact reachable-state simplification (constant controls pruned)",
                "3. Margolus Toffoli reduction (6 CX → 3 CX on |0⟩ target)",
                "4. Commuting inverse cancellation & diagonal phase merging",
                "5. Optimal bidirectional CX-subcircuit resynthesis (≤6 qubits)",
                "6. Post-measurement dead-gate elimination"
            ] : ["Transpiler disabled (raw lowered gates passed to router)"]
        ),
        "stage3_map_route" => Dict(
            "scale_mode" => scale_mode, "n_chiplets" => n_chiplets, "n_sites" => max_sites,
            "topology" => topology, "rows" => is_64 ? 8 : 4, "cols" => is_64 ? 8 : 4,
            "init_place" => init_place, "final_place" => final_place,
            "active_sites" => active_sites, "inner_sites_used" => inner_used,
            "per_chiplet_active" => per_chiplet,
            "swaps" => swaps, "swap_log" => swap_log,
            "two_qubit_routed" => two_q_routed,
            "intra_links" => intra_links, "seam_links" => seam_links,
            "seam_pct" => (intra_links + seam_links) > 0 ? round(100.0 * seam_links / (intra_links + seam_links); digits = 1) : 0.0,
            "grid_violations" => n_violations,
            "edge_loads" => edge_loads,
            "qasm_routed" => qasm_routed
        ),
        "stage4_mbqc_plan" => Dict(
            "n_ops" => length(pl.ops), "live_width" => lw, "dynamic" => pl.dynamic,
            "n_u" => n_u, "n_cz" => n_cz, "n_measure" => n_meas, "n_reset" => n_rst,
            "ops" => first(mbqc_ops, 400)
        ),
        "stage5_pic_control" => Dict(
            "fusion" => fusion,
            "clock" => Dict("MHz" => clk.MHz, "detect" => clk.detect, "settle" => clk.settle,
                            "route" => clk.route, "links" => clk.links, "reads" => clk.reads,
                            "spare" => clk.spare, "leaf" => clk.leaf, "boosted" => clk.boosted),
            "n_events" => length(tr.events),
            "events_shown" => max_ev,
            "total_cycles" => st.cycles,
            "duration_ns" => round(1000.0 * st.cycles / clk.MHz; digits = 1),
            "duration_us" => round(st.cycles / clk.MHz; digits = 4),
            "timing_ok" => isempty(broken_rules),
            "broken_rules" => broken_rules,
            "replay_ok" => replay_ok,
            "replay_error" => replay_err,
            "replayed_prob" => round(replayed_prob; digits = 6),
            "seed_used" => run_seed,
            "herald_retries" => tries_used - 1,
            "stats" => Dict("nodes" => st.nodes, "links" => st.links, "tries" => st.tries,
                            "reads" => st.reads, "peak_lanes" => st.peak_lanes,
                            "photons" => st.photons, "ancilla_photons" => st.ancilla_photons,
                            "total_photons" => st.total_photons, "ok" => st.ok,
                            "lost" => st.lost, "short" => st.short),
            "events" => events_json,
            "qpue_b64" => qpue_b64,
            "tsv" => tsv_str
        ),
        "stage6_execution" => Dict(
            "shots_requested" => shots, "shots_kept" => kept_shots, "shots_discarded" => discarded_shots,
            "herald_yield_pct" => round(100.0 * kept_shots / max(kept_shots + discarded_shots, 1); digits = 2),
            "traced_word" => traced_word, "traced_prob" => round(exp(tr.logp); digits = 6),
            "register" => has_cregs ? "classical register" : "logical qubits",
            "counts" => hist_json,
            "exact_reference" => exact_json,
            "tvd" => tvd,
            "loss_budgets" => loss_comp
        )
    )
end

# ------------------------------------------------------------------ Interactive Live 4x4 QEC Cycle Engine
"""Simulate a complete Steane [[7,1,3]] (13 lanes on 4x4) or [[4,2,2]] (6 lanes on 4x4) QEC cycle with
interactive fault injection on any data site, computing exact parity-check syndromes, Tier-1 FD-SOI LUT
decoding, zero-optical-cost Pauli-frame recovery, and a cycle-accurate 4x4 PIC animation event stream."""
function pramatra_qec_round(req::AbstractDict)
    init_modules!()
    code_name  = string(get(req, "code", "steane713"))
    fault_type = uppercase(string(get(req, "fault_type", "X"))) # NONE, X, Z, Y, ERASURE
    fault_idx  = round(Int, Float64(get(req, "fault_data_idx", 3))) # 1-based data qubit index
    topology   = string(get(req, "topology", "pgocs"))

    if code_name in ("surface_d5_64", "pg24_64")
        return _qec_round_64(code_name, fault_type, fault_idx, topology)
    end

    if code_name == "steane713"
        c = Main.QPUQEC.steane()
        # Layout on 4x4 grid (13 of 16 sites):
        # Row 0: d0(0) d1(1) d2(2) ax0(3)
        # Row 1: d3(4) d4(5) d5(6) ax1(7)
        # Row 2: az0(8) d6(9) spare(10) ax2(11)
        # Row 3: az1(12) az2(13) spare(14) spare(15)
        data_sites = [0, 1, 2, 4, 5, 6, 9]
        az_sites   = [8, 12, 13] # Z-stabilizer ancillas (detect X faults)
        ax_sites   = [3, 7, 11]  # X-stabilizer ancillas (detect Z faults)
        n_data = 7
        H = Int.(c.HX) # 3 x 7 Hamming check matrix (identical for X and Z in Steane)
        code_title = "Steane [[7,1,3]] CSS Code (13/16 Sites on 4×4 PIC)"
        can_correct = true
    else
        # [[4,2,2]] error detection: 4 data on inner square [5,6,9,10], Z-check on 1, X-check on 14
        data_sites = [5, 6, 9, 10]
        az_sites   = [1]
        ax_sites   = [14]
        n_data = 4
        H = ones(Int, 1, 4)
        code_title = "[[4,2,2]] Error-Detecting Code (6/16 Sites on 4×4 PIC)"
        can_correct = false
    end

    fault_idx = clamp(fault_idx, 1, n_data)
    eX = zeros(Int, n_data)
    eZ = zeros(Int, n_data)
    erased = falses(n_data)

    if fault_type == "X"
        eX[fault_idx] = 1
    elseif fault_type == "Z"
        eZ[fault_idx] = 1
    elseif fault_type == "Y"
        eX[fault_idx] = 1; eZ[fault_idx] = 1
    elseif fault_type == "ERASURE"
        erased[fault_idx] = true
        # Heralded photon erasure projects to a known-location Pauli X/Z error (50/50); model both flagged!
        eX[fault_idx] = 1; eZ[fault_idx] = 1
    end

    # Exact CSS syndromes: sZ = H * eX mod 2, sX = H * eZ mod 2
    sZ = [mod(sum(H[r, j] * eX[j] for j in 1:n_data), 2) for r in axes(H, 1)]
    sX = [mod(sum(H[r, j] * eZ[j] for j in 1:n_data), 2) for r in axes(H, 1)]

    # Decode via Tier-1 7nm FD-SOI LUT (Hamming syndrome -> exact 1-based column!)
    corrX = zeros(Int, n_data)
    corrZ = zeros(Int, n_data)
    decoded_q_x = 0
    decoded_q_z = 0
    decoder_action = "No error detected — logical state clean"
    decoder_latency_ns = 38.0
    logical_preserved = true

    if code_name == "steane713"
        syn_val_x = sZ[1] + 2 * sZ[2] + 4 * sZ[3] # 1..7 matches column of H = [1..7 in binary]!
        syn_val_z = sX[1] + 2 * sX[2] + 4 * sX[3]
        if fault_type == "ERASURE"
            # Known-location heralded erasure -> Tier-1 erasure decoder recovers with d-1 = 2 erasure tolerance
            decoded_q_x = fault_idx; decoded_q_z = fault_idx
            corrX[fault_idx] = eX[fault_idx]; corrZ[fault_idx] = eZ[fault_idx]
            decoder_latency_ns = 42.0
            decoder_action = "Heralded erasure at d[$(fault_idx-1)] (site s$(data_sites[fault_idx])) → Gaussian elimination / guarded-leaf cut + Pauli-frame recovery!"
        else
            if syn_val_x > 0
                decoded_q_x = syn_val_x; corrX[syn_val_x] = 1
            end
            if syn_val_z > 0
                decoded_q_z = syn_val_z; corrZ[syn_val_z] = 1
            end
            if syn_val_x > 0 || syn_val_z > 0
                ops = String[]
                syn_val_x > 0 && push!(ops, "X-frame flip on d[$(syn_val_x-1)] (s$(data_sites[syn_val_x]))")
                syn_val_z > 0 && push!(ops, "Z-frame flip on d[$(syn_val_z-1)] (s$(data_sites[syn_val_z]))")
                decoder_latency_ns = 64.0
                decoder_action = "Tier-1 FD-SOI LUT syndrome (sZ=$(join(sZ)), sX=$(join(sX))) → " * join(ops, " + ") * " (zero optical cost!)"
            end
        end
        resX = eX .⊻ corrX
        resZ = eZ .⊻ corrZ
        logical_preserved = all(==(0), resX) && all(==(0), resZ)
    else
        # [[4,2,2]]: error-detecting (distance 2) — flags single faults for post-selection / erasure recovery
        if fault_type == "ERASURE"
            corrX[fault_idx] = eX[fault_idx]; corrZ[fault_idx] = eZ[fault_idx]
            decoded_q_x = fault_idx; decoded_q_z = fault_idx
            decoder_latency_ns = 40.0
            decoder_action = "Heralded erasure on d[$(fault_idx-1)] (s$(data_sites[fault_idx])) localized by missing SNSPD click + parity checks!"
            logical_preserved = true
        elseif sZ[1] == 1 || sX[1] == 1
            decoder_latency_ns = 45.0
            decoder_action = "Distance-2 [[4,2,2]] DETECTED fault (sZ=$(sZ[1]), sX=$(sX[1])) — shot flagged & discarded (upgrade to Steane [[7,1,3]] for full correction!)"
            logical_preserved = false
        end
    end

    # Build a crisp, cycle-accurate 4x4 operational-semantics event stream for the QEC cycle!
    # Phases: INIT (data & ancillas) -> FAULT (if any) -> PROCESS (stabilizer links) -> READOUT (ancillas) -> QEC (decode & Pauli-frame fix)
    ev = Dict{String,Any}[]
    cyc = 0
    nid = 0
    add_ev!(tag, typ, l1, l2, tile, tr, ph, res, desc; step = 0) = begin
        nid_local = l1 >= 0 ? l1 + 1 : 0
        dac = Main.QPUClock.dac16(ph)
        push!(ev, Dict(
            "idx" => length(ev) + 1, "cycle" => cyc, "time_ns" => Float64(cyc),
            "type" => typ, "phase_tag" => tag,
            "lane" => l1, "lane2" => l2, "node" => nid_local, "node2" => l2 >= 0 ? l2 + 1 : 0,
            "tile" => tile, "try" => tr, "phase_rad" => round(ph; digits = 4),
            "dac" => Int(dac), "dac_hex" => @sprintf("0x%04X", dac),
            "result" => res, "step" => step, "desc" => desc
        ))
    end

    # 1. INIT: Load data sites & prepare Z/X check ancillas
    for (i, s) in enumerate(data_sites)
        add_ev!("INIT", "NODE", s, -1, -1, 3, 0.0, 0, "Data qubit d[$(i-1)] active in delay loop at site s$(s)")
    end
    cyc += 3
    for (i, s) in enumerate(az_sites)
        add_ev!("INIT", "NODE", s, -1, -1, 4, 0.0, 0, "Prepare Z-check ancilla az[$(i-1)] in |0⟩ at site s$(s)")
    end
    for (i, s) in enumerate(ax_sites)
        add_ev!("INIT", "NODE", s, -1, -1, 4, 0.0, 0, "Prepare X-check ancilla ax[$(i-1)] in |+⟩ at site s$(s)")
    end
    cyc += 4

    # 2. Optional Fault Event (visualized right on the data site!)
    fault_site = fault_type == "NONE" ? -1 : data_sites[fault_idx]
    if fault_type != "NONE"
        add_ev!("QEC", "FAULT", fault_site, -1, -1, 0, 0.0, 1,
                "INJECTED $(fault_type) FAULT on data qubit d[$(fault_idx-1)] at site s$(fault_site)!")
        cyc += 5
    end

    # 3. PROCESS: Stabilizer extraction links (Z checks then X checks)
    tile_id = 0
    for r in axes(H, 1)
        anc = az_sites[r]
        for j in 1:n_data
            H[r, j] == 1 || continue
            ds = data_sites[j]
            tile_id = (tile_id + 1) % 24
            add_ev!("PROCESS", "LINK", ds, anc, tile_id, 1, π / 2, 0,
                    "Z-check #$(r): Grice 75% optical link d[$(j-1)](s$(ds)) → az[$(r-1)](s$(anc))")
            cyc += 3
            add_ev!("PROCESS", "HERALD", ds, anc, tile_id, 1, π / 2, 128,
                    "Z-check #$(r) heralded CZ linked: s$(ds) ↔ s$(anc)")
            cyc += 2
        end
    end
    for r in axes(H, 1)
        anc = ax_sites[r]
        for j in 1:n_data
            H[r, j] == 1 || continue
            ds = data_sites[j]
            tile_id = (tile_id + 1) % 24
            add_ev!("PROCESS", "LINK", anc, ds, tile_id, 1, π / 2, 0,
                    "X-check #$(r): Grice 75% optical link ax[$(r-1)](s$(anc)) → d[$(j-1)](s$(ds))")
            cyc += 3
            add_ev!("PROCESS", "HERALD", anc, ds, tile_id, 1, π / 2, 128,
                    "X-check #$(r) heralded CZ linked: s$(anc) ↔ s$(ds)")
            cyc += 2
        end
    end

    # 4. READOUT: Measure all Z and X ancillas at SNSPDs
    for (r, anc) in enumerate(az_sites)
        add_ev!("READOUT", "READZ", anc, -1, anc, 1, 0.0, 0, "Route Z-check ancilla az[$(r-1)] (s$(anc)) to SNSPD")
    end
    for (r, anc) in enumerate(ax_sites)
        add_ev!("READOUT", "PHASE", anc, -1, anc, 1, 0.0, 0, "Set ReadTile $(anc) to X-basis (H) for ax[$(r-1)] (s$(anc))")
    end
    cyc += 4
    for (r, anc) in enumerate(az_sites)
        add_ev!("READOUT", "CLICKZ", anc, -1, anc, 1, 0.0, sZ[r],
                "Z-syndrome sZ[$(r-1)] = $(sZ[r]) on s$(anc) $(sZ[r] == 1 ? "(VIOLATED!)" : "(clean)")")
    end
    for (r, anc) in enumerate(ax_sites)
        add_ev!("READOUT", "CLICK", anc, -1, anc, 1, 0.0, sX[r],
                "X-syndrome sX[$(r-1)] = $(sX[r]) on s$(anc) $(sX[r] == 1 ? "(VIOLATED!)" : "(clean)")")
    end
    cyc += 5

    # 5. QEC DECODE & RECOVERY: Real-time 7nm FD-SOI decoder + Pauli-frame correction!
    corr_site = decoded_q_x > 0 ? data_sites[decoded_q_x] : (decoded_q_z > 0 ? data_sites[decoded_q_z] : -1)
    add_ev!("QEC", "QEC_DECODE", corr_site, -1, -1, 0, 0.0, logical_preserved ? 1 : 0,
            "FD-SOI Tier-1 Decoder ($(round(Int, decoder_latency_ns)) ns): $(decoder_action)")
    cyc += 5
    if corr_site >= 0 && logical_preserved
        add_ev!("QEC", "QEC_FIX", corr_site, -1, -1, 0, 0.0, 1,
                "Pauli-frame correction applied at site s$(corr_site) (0 optical gates!) — logical state restored ✓")
    end

    # Build site roles map for the 4x4 canvas
    site_roles = Dict{String,Any}()
    qlabels = fill("", 16)
    for (i, s) in enumerate(data_sites)
        site_roles[string(s)] = "data"; qlabels[s + 1] = "d[$(i-1)]"
    end
    for (i, s) in enumerate(az_sites)
        site_roles[string(s)] = "az"; qlabels[s + 1] = "az[$(i-1)]"
    end
    for (i, s) in enumerate(ax_sites)
        site_roles[string(s)] = "ax"; qlabels[s + 1] = "ax[$(i-1)]"
    end

    checks = Dict{String,Any}[]
    for r in axes(H, 1)
        supp = [data_sites[j] for j in 1:n_data if H[r, j] == 1]
        push!(checks, Dict("kind" => "Z", "index" => r - 1, "anc_site" => az_sites[r], "support_sites" => supp, "syndrome" => sZ[r]))
        push!(checks, Dict("kind" => "X", "index" => r - 1, "anc_site" => ax_sites[r], "support_sites" => supp, "syndrome" => sX[r]))
    end

    Dict(
        "ok" => true,
        "code" => code_name, "title" => code_title, "topology" => topology,
        "data_sites" => data_sites, "az_sites" => az_sites, "ax_sites" => ax_sites,
        "site_roles" => site_roles, "qlabels_by_site" => qlabels,
        "fault_type" => fault_type, "fault_data_idx" => fault_idx, "fault_site" => fault_site,
        "syndrome_Z" => sZ, "syndrome_X" => sX,
        "decoded_site" => corr_site,
        "decoder_latency_ns" => decoder_latency_ns,
        "decoder_action" => decoder_action,
        "logical_preserved" => logical_preserved,
        "can_correct" => can_correct,
        "checks" => checks,
        "total_cycles" => cyc + 2,
        "events" => ev
    )
end

# ------------------------------------------------------------------ Live Architecture & Physics Spec Payload
function pramatra_arch_data()
    init_modules!()
    # 1. TLS Er3+:LiNbO3 physics (exact equations & Yang et al. 2023 arXiv:2211.12449 / default_tls_spec constants from src/tlsqpu.jl)
    lam_um = 1.532; n_ln = 2.211; tau_s = 2.5e-3; em_eff = 0.0385
    hom_lw = 1.8e3; sd_fwhm = 122e3; mem_T2 = 1.3; pulse_fid = 0.99; t_reset = 10e-6
    Q_rad = 1.0e6; Q_fab = 1.58e5; V_um3 = 0.45; kap_ratio = 1.5
    Qi = 1 / (1 / Q_rad + 1 / Q_fab); Q_tot = Qi / (1 + kap_ratio)
    ideal_P = 3 / (4π^2) * (lam_um / n_ln)^3 * Q_tot / V_um3
    P_cav = em_eff * ideal_P; g0 = 1 / tau_s; gamma = g0 * (1 + P_cav)
    beta = P_cav / (1 + P_cav); escape = kap_ratio / (1 + kap_ratio)
    # Exact Simpson visibility integral from src/tlsqpu.jl with 500 ns temporal post-selection window (suppresses 122 kHz spectral diffusion!)
    W_win = 0.5e-6; deph = π * hom_lw
    sg = 2π * sd_fwhm / 2.3548200450309493 * sqrt(2); kept = -expm1(-gamma * W_win)
    a_v = gamma + 2 * deph; T_v = min(W_win, 40 / a_v, sg > 0 ? 9 / sg : Inf); N_v = 100; u0 = exp(-a_v * T_v); s_v = 0.0
    for i in 0:N_v
        t_ = -log(max(u0, 1 - (1 - u0) * i / N_v)) / a_v
        s_v += (i == 0 || i == N_v ? 1 : isodd(i) ? 4 : 2) * exp(-(sg * t_)^2 / 2)
    end
    V_hom = gamma / a_v * s_v * (1 - u0) / (3 * N_v) / kept
    tw = 4 / gamma; eta_lk = pulse_fid * beta * escape * -expm1(-4.0) * 10^(-(1.0 + 1.0) / 10) * 0.95
    p_lk = eta_lk^2 / 2 * kept; t_try = 2 * tw + t_reset; pd = 2 * 10.0 * tw
    fd = min(1.0, 2 * pd / (eta_lk + 2 * pd)); F_bell = (1 - fd) * (1 + V_hom) / 2 + fd / 4
    tls_specs = Dict(
        "ion" => "¹⁶⁷Er³⁺ in X-cut Thin-Film LiNbO₃ Nanobeam Cavity",
        "wavelength_nm" => round(lam_um * 1000; digits = 1),
        "purcell_P" => round(P_cav; digits = 1),
        "cavity_Q" => round(Int, Q_tot),
        "mode_vol_um3" => V_um3,
        "beta_pct" => round(100 * beta; digits = 2),
        "escape_pct" => round(100 * escape; digits = 1),
        "window_ns" => round(Int, W_win * 1e9),
        "visibility_pct" => round(100 * V_hom; digits = 2),
        "bell_fidelity_pct" => round(100 * F_bell; digits = 2),
        "link_rate_kHz" => round((p_lk / t_try) / 1e3; digits = 3),
        "mem_coherence_s" => mem_T2,
        "source_ref" => "Yang et al. 2023 (arXiv:2211.12449) & src/tlsqpu.jl"
    )

    # 2. Photonic 4x4 Architectures & Loss Budgets (live from src/qpu44.jl)
    arches = [
        begin
            ll = Main.loss_budget_arch(sym; role = :link, inner_site = true)
            lr = Main.loss_budget_arch(sym; role = :read, inner_site = true)
            Dict("id" => string(sym), "name" => nm, "link_loss_pct" => round(100 * ll.total; digits = 2),
                 "read_loss_pct" => round(100 * lr.total; digits = 2),
                 "breakdown" => [Dict("part" => k, "pct" => round(100 * v; digits = 2)) for (k, v) in ll.parts])
        end
        for (sym, nm) in (
            (:grid_today,   "4×4 Grid Today (1310 nm, published parts)"),
            (:pgocs_target, "PRAMATRA v2 PG-OCS (4-stage WINC + wg-SNSPD)"),
            (:pgocs_sin,    "PRAMATRA v2 On-Chip Si₃N₄ Spiral Delay"),
            (:proto_810nm,  "Benchtop <\$20k 810 nm Si₃N₄ + Room-T Si-SPAD")
        )
    ]

    # 3. QEC Code Family Table (live from src/qpuqec.jl)
    QE = Main.QPUQEC
    codes_list = [
        (QE.steane(),             "1 × (4×4 chip) — 13/16 lanes!",   "Single-chip distance-3 CSS demo"),
        (QE.surface(3),           "2 × (4×4 chiplets)",              "Rotated surface code d=3"),
        (QE.surface(5),           "4 × (4×4 chiplets)",              "Rotated surface code d=5"),
        (QE.bicycle(6, 6, 6),     "9 × (4×4 chiplets) via PG-OCS",   "Gross-family QLDPC [[72,12,6]]"),
        (QE.bicycle(12, 6, 12),   "18 × (4×4 chiplets) via PG-OCS",  "High-rate QLDPC [[144,12,12]]"),
    ]
    qec_table = [Dict(
        "name" => c.name, "n" => length(c), "k" => QE.k_logical(c), "d" => c.d,
        "rate" => round(QE.k_logical(c) / length(c); digits = 3),
        "chiplets" => chips, "role" => role
    ) for (c, chips, role) in codes_list]

    # 4. <$20k Benchtop BOM (live from src/qpu44.jl)
    bom  = Main.bom_20k()

    # 5. Palomar PG-OCS Scale-Out Specs (verified in scripts/124_palomar_ocs_llm_fdtd.jl & 92_ocs_capstone.jl)
    ocs_specs = Dict(
        "topology" => "Palomar-Class Projective-Plane PG(2,q) Strict-Sense Non-Blocking Optical Switch",
        "mzi_il_dB" => 0.014,
        "mzi_xt_dB" => -57.2,
        "mzi_rl_dB" => -43.6,
        "winc_stage_dB" => 0.032,
        "ports_scale" => "16 (4×4 intra-chip) → 91 (PG(2,9)) → 136×136 (PG(2,5)×5 Palomar) → 512 chiplets",
        "async_buffer_timeout_pct" => "< 0.8% (down from 87–100% on-demand)",
        "decoder" => "GF FDX Fusion 7 nm FD-SOI CMOS 2-Tier RT Decoder (Tier-1 UF/LUT <150 ns + Tier-2 BP+OSD-2)",
        "drc_lvs" => "5.0 × 5.0 mm Binary GDSII — 0 KLayout DRC, 0 Optical/Electrical LVS"
    )

    Dict(
        "tls" => tls_specs,
        "architectures" => arches,
        "qec_codes" => qec_table,
        "ocs" => ocs_specs,
        "bom20k" => Dict("total_usd" => bom.total_usd, "budget_usd" => bom.budget_usd,
                         "two_fold_Hz" => round(Int, bom.two_fold_Hz), "scope" => bom.scope,
                         "items" => [Dict("subsystem" => x.subsystem, "part" => x.part, "qty" => x.qty, "total_usd" => x.total_usd) for x in bom.items])
    )
end

# Load all MetaFD PRAMATRA modules at top-level world age, then include scale-out / audit / FlowAlgebra-CAD endpoints
init_modules!()
include(joinpath(@__DIR__, "scaleout_engine.jl"))

# ------------------------------------------------------------------ FlowAlgebra (APL), PG(n,q) & Reprogrammable PIC ASIC CAD API
const STUDIO_ASIC_CACHE = Dict{String,Dict{String,Any}}()
const LAST_ASIC_ID = Ref("")
const SHOR_STUDY_CACHE = Ref{Any}(nothing)

function _get_shor_study()
    if SHOR_STUDY_CACHE[] === nothing
        FA = Main.QPUFlowAlgebra
        SHOR_STUDY_CACHE[] = Dict(
            "bicycle" => FA.shor_pg_feasibility_study(; bit_sizes = [4, 5, 16, 64, 128, 256, 512, 1024, 2048],
                                                      regimes = ["target_ft", "realistic_3sig", "pessimistic_trim", "pessimistic_raw"],
                                                      code_family = "bicycle_qldpc"),
            "surface" => FA.shor_pg_feasibility_study(; bit_sizes = [16, 128, 2048],
                                                      regimes = ["realistic_3sig", "pessimistic_trim", "pessimistic_raw"],
                                                      code_family = "surface"),
        )
    end
    SHOR_STUDY_CACHE[]
end

function pramatra_flow_presets()
    FA = Main.QPUFlowAlgebra
    Dict(
        "ok" => true,
        "presets" => FA.FLOW_PRESETS,
        "error_regimes" => [Dict("id" => r.id, "label" => r.label, "p_2q" => r.p_2q, "p_seam" => r.p_seam,
                                 "il_mzi_dB" => r.il_mzi_dB, "xt_mzi_dB" => r.xt_mzi_dB) for r in FA.ERROR_REGIMES],
        "shor_study" => _get_shor_study(),
    )
end

function pramatra_pg_nq_custom(req::AbstractDict = Dict{String,Any}())
    FA = Main.QPUFlowAlgebra
    mode   = string(get(req, "mode", "pg_hyp"))
    n_dim  = _to_int(get(req, "n_dim", 3), 3)
    q      = _to_int(get(req, "q", 4), 4)
    q1     = _to_int(get(req, "q1", 4), 4)
    q2     = _to_int(get(req, "q2", 4), 4)
    src    = _to_int(get(req, "src", 0), 0)
    dst    = _to_int(get(req, "dst", 11), 11)
    regime = string(get(req, "regime_id", "realistic_3sig"))
    FA.pg_nq_design(; mode = mode, n_dim = n_dim, q = q, q1 = q1, q2 = q2, src = src, dst = dst, regime_id = regime)
end

function pramatra_flow_compile(req::AbstractDict)
    FA  = Main.QPUFlowAlgebra
    CAD = Main.QPUReprogCAD
    src = string(get(req, "flow_code", FA.FLOW_PRESETS[1]["flow_code"]))
    p_phys_v = get(req, "p_phys", 0.0025)
    p_phys = p_phys_v isa Number ? Float64(p_phys_v) : something(tryparse(Float64, string(p_phys_v)), 0.0025)
    p_phys = clamp(p_phys, 0.0001, 0.025)
    code_family = string(get(req, "code_family", "bicycle_qldpc"))
    override_bits   = _to_int(get(req, "override_bits", 0), 0)
    override_aqft_k = _to_int(get(req, "override_aqft_k", -1), -1)
    fabric_mode = string(get(req, "fabric_mode", "auto"))

    fp = FA.compile_flow_program(src; override_bits = override_bits, override_aqft_k = override_aqft_k)
    sc = FA.error_aware_scaleout(n_logical = fp.n_logical, n_t_gates = fp.n_t_gates,
                                 depth_cycles = fp.depth_est, p_phys = p_phys,
                                 code_family = code_family)

    reg_id = string(get(sc, "regime_id", "realistic_3sig"))
    fab = if fabric_mode == "auto"
        q1_a = max(2, Int(get(sc, "q1", 4)))
        q2_a = max(2, Int(get(sc, "q2", 4)))
        # Cap visual interactive plane order at 16 for responsive canvas rendering while keeping exact metrics in scaleout!
        FA.pg_nq_design(mode = "hier_pg2", q1 = min(q1_a, 16), q2 = min(q2_a, 16), src = 0, dst = 13, regime_id = reg_id)
    else
        FA.pg_nq_design(
            mode = fabric_mode,
            n_dim = _to_int(get(req, "n_dim", 3), 3),
            q = _to_int(get(req, "q", 4), 4),
            q1 = _to_int(get(req, "q1", max(2, Int(get(sc, "q1", 4)))), 4),
            q2 = _to_int(get(req, "q2", max(2, Int(get(sc, "q2", 4)))), 4),
            src = _to_int(get(req, "src", 0), 0),
            dst = _to_int(get(req, "dst", 13), 13),
            regime_id = reg_id
        )
    end

    bs = CAD.compile_qpu_bitstream(fp, sc, fab; p_phys = p_phys, asic_template_id = LAST_ASIC_ID[])
    proj = CAD.build_project_json(fp, sc, fab, bs)

    Dict(
        "ok" => true,
        "flow" => proj["flow_algebra"],
        "scaleout" => sc,
        "fabric" => fab,
        "bitstream" => bs,
        "project" => proj,
    )
end

function pramatra_asic_build(req::AbstractDict)
    CAD = Main.QPUReprogCAD
    comp = pramatra_flow_compile(req)
    proj = comp["project"]
    cad  = CAD.build_reprogrammable_pic_asic(proj; out_dir = ASIC_OUT_DIR[])
    tid  = cad["asic_template_id"]
    STUDIO_ASIC_CACHE[tid] = cad
    LAST_ASIC_ID[] = tid
    Dict(
        "ok" => true,
        "cad" => cad,
        "flow" => comp["flow"],
        "scaleout" => comp["scaleout"],
        "fabric" => comp["fabric"],
        "bitstream" => comp["bitstream"],
        "project" => proj,
        "gds_download_url" => "/api/pramatra/studio-file/" * cad["gds_filename"],
        "project_download_url" => "/api/pramatra/studio-file/" * cad["project_json_filename"],
    )
end

function pramatra_asic_reprogram(req::AbstractDict)
    CAD = Main.QPUReprogCAD
    FA  = Main.QPUFlowAlgebra
    tid = string(get(req, "asic_template_id", LAST_ASIC_ID[]))
    if !haskey(STUDIO_ASIC_CACHE, tid)
        # Auto-build baseline Shor ASIC if user hits reprogram directly!
        res0 = pramatra_asic_build(Dict("flow_code" => FA.FLOW_PRESETS[1]["flow_code"], "fabric_mode" => "hier_pg2", "q1" => 4, "q2" => 4))
        tid = res0["cad"]["asic_template_id"]
    end
    asic = STUDIO_ASIC_CACHE[tid]
    new_code = string(get(req, "new_flow_code", FA.FLOW_PRESETS[3]["flow_code"]))
    p_phys_v = get(req, "p_phys", 0.0025)
    p_phys = p_phys_v isa Number ? Float64(p_phys_v) : something(tryparse(Float64, string(p_phys_v)), 0.0025)
    code_family = string(get(req, "code_family", "bicycle_qldpc"))
    CAD.reprogram_pic_asic(asic, new_code; p_phys = clamp(p_phys, 0.0001, 0.025), code_family = code_family)
end

end # module PramatraEngine
