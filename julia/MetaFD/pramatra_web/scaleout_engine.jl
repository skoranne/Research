# PRAMATRA Scale-Out Engine:
#   (1) Critical Review of Error, Loss, Operational Efficiency & Physical vs Logical Qubits
#   (2) 4 x (4x4) = 64-Qubit Multi-Chiplet Cluster Router (2x2 Torus vs Dhillon-Karmarkar PG-OCS)
#   (3) Large-Scale Multi-Dimensional Torus (2D/3D/4D) & Dhillon-Karmarkar PG(2,q) OCS Explorer
# Included inside module PramatraEngine.

# ------------------------------------------------------------------ 64-Qubit (4 x 4x4) QASM Example Library
const SCALE64_EXAMPLES = [
    Dict(
        "id" => "bell_seam_64",
        "name" => "4-Chiplet Distributed GHZ-8 (Seams C0→C3)",
        "category" => "64Q Scale-Out",
        "qubits" => 8,
        "scale_mode" => "cluster_64",
        "summary" => "Spreads an 8-qubit GHZ state across all 4 PRAMATRA 4×4 chiplets (2 qubits/chiplet) over inter-chiplet optical seams.",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// 8-qubit GHZ state distributed across 4x (4x4) chiplets (C0, C1, C2, C3)
qreg c0[2];
qreg c1[2];
qreg c2[2];
qreg c3[2];
creg m[8];
h c0[0];
cx c0[0],c0[1];
// Cross-chiplet optical seam links C0->C1, C0->C2, C1->C3
cx c0[0],c1[0];
cx c1[0],c1[1];
cx c0[1],c2[0];
cx c2[0],c2[1];
cx c1[1],c3[0];
cx c3[0],c3[1];
measure c0[0] -> m[0];
measure c0[1] -> m[1];
measure c1[0] -> m[2];
measure c1[1] -> m[3];
measure c2[0] -> m[4];
measure c2[1] -> m[5];
measure c3[0] -> m[6];
measure c3[1] -> m[7];
"""
    ),
    Dict(
        "id" => "steane_cnot_64",
        "name" => "Transversal Logical CNOT (2× Steane [[7,1,3]] = 14Q)",
        "category" => "64Q Logical QEC",
        "qubits" => 14,
        "scale_mode" => "cluster_64",
        "summary" => "Encodes two fault-tolerant Steane [[7,1,3]] logical qubits on Chiplet 0 (|+⟩_L) and Chiplet 1 (|0⟩_L), then executes a 7-trunk parallel transversal logical CNOT across the optical OCS seam!",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// Two Steane [[7,1,3]] logical blocks on 4x(4x4) cluster + transversal logical CNOT across optical seam!
qreg a[7];
qreg b[7];
creg c[14];
// Encode Logical Block A in |+>_L on Chiplet 0
h a[0]; h a[1]; h a[3];
cx a[0],a[2]; cx a[0],a[4]; cx a[0],a[6];
cx a[1],a[2]; cx a[1],a[5]; cx a[1],a[6];
cx a[3],a[4]; cx a[3],a[5]; cx a[3],a[6];
h a[0]; h a[1]; h a[2]; h a[3]; h a[4]; h a[5]; h a[6];
// Encode Logical Block B in |0>_L on Chiplet 1
h b[0]; h b[1]; h b[3];
cx b[0],b[2]; cx b[0],b[4]; cx b[0],b[6];
cx b[1],b[2]; cx b[1],b[5]; cx b[1],b[6];
cx b[3],b[4]; cx b[3],b[5]; cx b[3],b[6];
// 7-trunk parallel transversal logical CNOT across inter-chiplet optical OCS seam!
cx a[0],b[0];
cx a[1],b[1];
cx a[2],b[2];
cx a[3],b[3];
cx a[4],b[4];
cx a[5],b[5];
cx a[6],b[6];
measure a[0] -> c[0]; measure a[1] -> c[1]; measure a[2] -> c[2]; measure a[3] -> c[3];
measure a[4] -> c[4]; measure a[5] -> c[5]; measure a[6] -> c[6];
measure b[0] -> c[7]; measure b[1] -> c[8]; measure b[2] -> c[9]; measure b[3] -> c[10];
measure b[4] -> c[11]; measure b[5] -> c[12]; measure b[6] -> c[13];
"""
    ),
    Dict(
        "id" => "ghz16_64",
        "name" => "16-Qubit Distributed GHZ (All 4 Chiplets)",
        "category" => "64Q Scale-Out",
        "qubits" => 16,
        "scale_mode" => "cluster_64",
        "summary" => "16-qubit GHZ star spread evenly across all 4 chiplets (4 qubits per 4×4 die), demonstrating inter-chiplet optical seams and 0-SWAP Dhillon–Karmarkar PG-OCS routing.",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// 16-qubit GHZ across 4x (4x4) chiplets (4 qubits per chiplet)
qreg c0[4];
qreg c1[4];
qreg c2[4];
qreg c3[4];
creg out[16];
h c0[0];
// Inter-chiplet spine
cx c0[0],c1[0];
cx c0[0],c2[0];
cx c1[0],c3[0];
// Local fan-out inside each 4x4 chiplet
cx c0[0],c0[1]; cx c0[0],c0[2]; cx c0[0],c0[3];
cx c1[0],c1[1]; cx c1[0],c1[2]; cx c1[0],c1[3];
cx c2[0],c2[1]; cx c2[0],c2[2]; cx c2[0],c2[3];
cx c3[0],c3[1]; cx c3[0],c3[2]; cx c3[0],c3[3];
measure c0[0] -> out[0]; measure c0[1] -> out[1]; measure c0[2] -> out[2]; measure c0[3] -> out[3];
measure c1[0] -> out[4]; measure c1[1] -> out[5]; measure c1[2] -> out[6]; measure c1[3] -> out[7];
measure c2[0] -> out[8]; measure c2[1] -> out[9]; measure c2[2] -> out[10]; measure c2[3] -> out[11];
measure c3[0] -> out[12]; measure c3[1] -> out[13]; measure c3[2] -> out[14]; measure c3[3] -> out[15];
"""
    ),
    Dict(
        "id" => "qft8_64",
        "name" => "8-Qubit Distributed QFT (Torus SWAPs vs DK-OCS 0 SWAPs)",
        "category" => "64Q Algorithms",
        "qubits" => 8,
        "scale_mode" => "cluster_64",
        "summary" => "All-to-all controlled phase rotations across 4 chiplets: exposes the massive SWAP penalty on a 2×2 Torus vs 0 SWAPs on the Dhillon–Karmarkar PG(2,q) OCS!",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// 8-qubit Distributed QFT on entangled 4-chiplet input (stresses Torus SWAPs vs Dhillon-Karmarkar 0-SWAP OCS!)
qreg c0[2];
qreg c1[2];
qreg c2[2];
qreg c3[2];
creg out[8];
// Prepare entangled Bell pairs on each of the 4 chiplets so all QFT controls are genuinely quantum!
h c0[0]; cx c0[0],c0[1];
h c1[0]; cx c1[0],c1[1];
h c2[0]; cx c2[0],c2[1];
h c3[0]; cx c3[0],c3[1];
// Cross-chiplet QFT controlled phase rotations across C0, C1, C2, C3
h c0[0];
cu1(pi/2) c0[1],c0[0];
cu1(pi/4) c1[0],c0[0];
cu1(pi/8) c1[1],c0[0];
cu1(pi/16) c2[0],c0[0];
cu1(pi/32) c3[0],c0[0];
h c0[1];
cu1(pi/2) c1[0],c0[1];
cu1(pi/4) c2[0],c0[1];
cu1(pi/8) c3[0],c0[1];
h c1[0];
cu1(pi/2) c1[1],c1[0];
cu1(pi/4) c2[1],c1[0];
h c1[1];
cu1(pi/2) c2[0],c1[1];
h c2[0];
cu1(pi/2) c2[1],c2[0];
h c2[1];
cu1(pi/2) c3[0],c2[1];
h c3[0];
cu1(pi/2) c3[1],c3[0];
h c3[1];
measure c0[0] -> out[0]; measure c0[1] -> out[1];
measure c1[0] -> out[2]; measure c1[1] -> out[3];
measure c2[0] -> out[4]; measure c2[1] -> out[5];
measure c3[0] -> out[6]; measure c3[1] -> out[7];
"""
    ),
    Dict(
        "id" => "lattice_surgery_64",
        "name" => "Dual Surface d=3 Lattice Surgery Merge (20Q / 4 Chiplets)",
        "category" => "64Q Logical QEC",
        "qubits" => 20,
        "scale_mode" => "cluster_64",
        "summary" => "Two 9-data-qubit rotated Surface d=3 patches on Chiplets C0/C2 & C1/C3 merged by 2 boundary XX lattice-surgery seam ancillas across the optical interconnect!",
        "qasm" => """OPENQASM 2.0;
include "qelib1.inc";
// Dual Surface d=3 patches (L[0..8] on Left chiplets, R[0..8] on Right chiplets) + 2 boundary XX-merge seam ancillas!
qreg L[9];
qreg R[9];
qreg m[2];
creg syn[2];
// Prepare |+>_L boundary states on both patches
h L[2]; h L[5]; h L[8];
h R[0]; h R[3]; h R[6];
// Lattice-surgery XX boundary parity measurements across Chiplet 0/2 <-> Chiplet 1/3 optical seam
h m[0];
cx m[0],L[2]; cx m[0],L[5];
cx m[0],R[0]; cx m[0],R[3];
h m[0];
h m[1];
cx m[1],L[5]; cx m[1],L[8];
cx m[1],R[3]; cx m[1],R[6];
h m[1];
measure m[0] -> syn[0];
measure m[1] -> syn[1];
"""
    ),
]

# ------------------------------------------------------------------ 64-Site (4 x 4x4) Geometry & Router
# Physical site ID s in 0..63:
#   chiplet(s) = s ÷ 16 in 0..3  (arranged 2x2: C0=top-left, C1=top-right, C2=bottom-left, C3=bottom-right)
#   local(s)   = s % 16 in 0..15 (4x4 local grid inside its chiplet)
#   global 8x8 macro coordinates:
#     gr = 4 * (chiplet ÷ 2) + (local ÷ 4) in 0..7
#     gc = 4 * (chiplet % 2) + (local % 4) in 0..7
_chiplet_of(s::Int) = s ÷ 16
_local_of(s::Int) = s % 16
_macro_xy(s::Int) = (4 * ((s ÷ 16) ÷ 2) + ((s % 16) ÷ 4), 4 * ((s ÷ 16) % 2) + ((s % 16) % 4))
function _site_from_macro(r::Int, c::Int)
    rr = mod(r, 8); cc = mod(c, 8)
    ch = (rr ÷ 4) * 2 + (cc ÷ 4)
    loc = (rr % 4) * 4 + (cc % 4)
    16 * ch + loc
end
function _torus8_dist(a::Int, b::Int)
    ra, ca = _macro_xy(a); rb, cb = _macro_xy(b)
    dr = abs(ra - rb); dr = min(dr, 8 - dr)
    dc = abs(ca - cb); dc = min(dc, 8 - dc)
    dr + dc
end
_torus8_adj(a::Int, b::Int) = _torus8_dist(a, b) == 1
function _torus8_neighbors(a::Int)
    r, c = _macro_xy(a)
    (_site_from_macro(r - 1, c), _site_from_macro(r + 1, c),
     _site_from_macro(r, c - 1), _site_from_macro(r, c + 1))
end

"Assign logical qubits to the 4 chiplets (64 sites) respecting multi-register chiplet intent (c0/c1/c2/c3, a/b, L/R) or greedy partitioning."
function _initial_place_64(c, ops)
    n = c.n
    pos = fill(-1, n)
    free = Set(0:63)

    # Check if qreg names hint chiplet affinity (c0/c1/c2/c3, a/b, L/R)
    reg_chip = Dict{Int,Int}()
    for (ridx, (rname, roff, rsz)) in enumerate(c.qregs)
        rn = lowercase(rname)
        ch = if rn == "c0" || rn == "a" || rn == "l"; 0
             elseif rn == "c1" || rn == "b" || rn == "r"; 1
             elseif rn == "c2" || rn == "m"; 2
             elseif rn == "c3"; 3
             else; (ridx - 1) % 4
             end
        for k in 0:(rsz - 1)
            reg_chip[roff + k] = ch
        end
    end

    # Interaction weights
    w = zeros(Int, n, n)
    for o in ops
        if o.kind == "gate" && length(o.g.qubits) == 2
            a, b = o.g.qubits .+ 1; w[a, b] += 1; w[b, a] += 1
        end
    end
    # Preferred center site inside each chiplet (local site 5 = inner center)
    ch_centers = [5, 21, 37, 53]
    for q in sortperm([-sum(w[i, :]) for i in 1:n]; alg = MergeSort)
        pref_ch = get(reg_chip, q - 1, (q - 1) % 4)
        # Prefer free sites inside pref_ch first, else closest free site on torus
        cands = [s for s in (16 * pref_ch):(16 * pref_ch + 15) if s in free]
        isempty(cands) && (cands = collect(free))
        ctr = ch_centers[pref_ch + 1]
        cost(s) = sum(w[q, j] * _torus8_dist(s, pos[j]) for j in 1:n if pos[j] >= 0; init = 0) * 100 + _torus8_dist(s, ctr)
        best_s = argmin(cost, cands)
        pos[q] = best_s
        delete!(free, best_s)
    end
    pos
end

"""Route an OpenQASM program onto the 4 x (4x4) = 64-site PRAMATRA cluster using either:
  - `torus_2x2`: 8x8 2D Torus across the 4 chiplets (nearest-neighbor intra-chip + wrap-around optical seams + SABRE SWAPs)
  - `dk_pgocs`:  Dhillon-Karmarkar Projective-Plane OCS connecting all 4 chiplets all-to-all (0 SWAPs!)."""
function _route_64_detailed(src::AbstractString; topology::String = "dk_pgocs", cancel::Bool = true)
    raw = Any[]; c = Main.qc_parse(src; maxq = 64, ops = raw); n = c.n
    ops = Main.QOP[]
    for o in raw
        x = (kind = o[1], g = nothing, q = o[1] == "gate" ? -1 : Int(o[2]),
             c = o[1] == "measure" ? Int(o[3]) : -1, cond = o[end - 1], val = BigInt(o[end]))
        o[1] == "gate" || (push!(ops, x); continue)
        for l in Main.qc_lower(c.gates[o[2]])
            push!(ops, (; x..., g = l))
        end
    end

    init_pos = _initial_place_64(c, ops)

    if topology == "dk_pgocs" || topology == "pgocs"
        out = Main.QOP[]
        edge_counts = Dict{Tuple{Int,Int},Int}()
        intra_links = 0; seam_links = 0
        for o in ops
            if o.kind != "gate"
                push!(out, (; o..., q = init_pos[o.q + 1]))
            else
                qs = [init_pos[x + 1] for x in o.g.qubits]
                if length(qs) == 2
                    u, v = min(qs[1], qs[2]), max(qs[1], qs[2])
                    edge_counts[(u, v)] = get(edge_counts, (u, v), 0) + 1
                    _chiplet_of(u) == _chiplet_of(v) ? (intra_links += 1) : (seam_links += 1)
                end
                push!(out, (; o..., g = Main.QcGate(o.g.name, qs, o.g.params)))
            end
        end
        c2 = (; qregs = [("s", 0, 64)], cregs = c.cregs)
        edges_json = [Dict("u" => u, "v" => v, "count" => cnt,
                           "neighbor" => _torus8_adj(u, v),
                           "is_seam" => _chiplet_of(u) != _chiplet_of(v),
                           "chiplets" => [_chiplet_of(u), _chiplet_of(v)])
                      for ((u, v), cnt) in sort(collect(edge_counts); by = x -> (-x[2], x[1]))]
        return (qasm = Main.qo_write(out, c2), init_place = init_pos, final_place = copy(init_pos),
                swaps = 0, swap_log = Dict{String,Any}[], two_qubit = Main.qo_links(out),
                intra_links = intra_links, seam_links = seam_links,
                edge_loads = edges_json, violations = 0)
    end

    # 2x2 Torus (8x8 periodic mesh across 4 chiplets) with SABRE lookahead SWAP routing
    two_idx = [i for (i, o) in enumerate(ops) if o.kind == "gate" && length(o.g.qubits) == 2]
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
            while !_torus8_adj(pos[q[1] + 1], pos[q[2] + 1])
                (hops += 1) > 20 && error("64-site torus router stuck")
                p1, p2 = pos[q[1] + 1], pos[q[2] + 1]; cur_d = _torus8_dist(p1, p2)
                best_sc = (typemax(Int), typemax(Int))
                best_mv = (p1, first(_torus8_neighbors(p1)), 1)
                for (side, u, other) in ((1, p1, p2), (2, p2, p1))
                    for v in _torus8_neighbors(u)
                        _torus8_dist(v, other) < cur_d || continue
                        k = findfirst(==(v), pos); pos[q[side] + 1] = v; k === nothing || (pos[k] = u)
                        sc = 0
                        for (wi, fi) in enumerate(fut)
                            fq = ops[fi].g.qubits; sc += (9 - wi) * _torus8_dist(pos[fq[1] + 1], pos[fq[2] + 1])
                        end
                        pos[q[side] + 1] = u; k === nothing || (pos[k] = v)
                        # Prefer keeping swaps intra-chip when lookahead ties!
                        seam_pen = _chiplet_of(u) != _chiplet_of(v) ? 1 : 0
                        key_ = (sc, seam_pen)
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
                    "is_seam" => _chiplet_of(ua) != _chiplet_of(ub),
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

    edge_counts = Dict{Tuple{Int,Int},Int}()
    intra_links = 0; seam_links = 0; viol = 0
    for o in out
        if o.kind == "gate" && length(o.g.qubits) == 2
            u, v = min(o.g.qubits[1], o.g.qubits[2]), max(o.g.qubits[1], o.g.qubits[2])
            edge_counts[(u, v)] = get(edge_counts, (u, v), 0) + 1
            _chiplet_of(u) == _chiplet_of(v) ? (intra_links += 1) : (seam_links += 1)
            _torus8_adj(u, v) || (viol += 1)
        end
    end
    c2 = (; qregs = [("s", 0, 64)], cregs = c.cregs)
    edges_json = [Dict("u" => u, "v" => v, "count" => cnt,
                       "neighbor" => _torus8_adj(u, v),
                       "is_seam" => _chiplet_of(u) != _chiplet_of(v),
                       "chiplets" => [_chiplet_of(u), _chiplet_of(v)])
                  for ((u, v), cnt) in sort(collect(edge_counts); by = x -> (-x[2], x[1]))]
    (qasm = Main.qo_write(out, c2), init_place = init_pos, final_place = pos,
     swaps = swaps, swap_log = swap_log, two_qubit = Main.qo_links(out),
     intra_links = intra_links, seam_links = seam_links,
     edge_loads = edges_json, violations = viol)
end

# ------------------------------------------------------------------ 64-Site Live QEC Round (Surface d=5 & PG(2,4))
function _qec_round_64(code_name::String, fault_type::String, fault_idx::Int, topology::String)
    QE = Main.QPUQEC
    if code_name == "surface_d5_64"
        c = QE.surface(5) # 25 data + 12 X checks + 12 Z checks = 49 lanes across 4 chiplets!
        # Map 5x5 rotated surface data grid cleanly across the 4x (4x4) chiplets:
        # Data rows 0..4, cols 0..4 placed inside the 8x8 macro grid (rows 1..5, cols 1..5)!
        data_sites = [_site_from_macro(1 + r, 1 + col) for r in 0:4 for col in 0:4]
        # Place 12 Z-checks and 12 X-checks on remaining perimeter sites across C0..C3
        used = Set(data_sites)
        free_sites = [s for s in 0:63 if !(s in used)]
        az_sites = free_sites[1:size(c.HZ, 1)]
        ax_sites = free_sites[(size(c.HZ, 1) + 1):(size(c.HZ, 1) + size(c.HX, 1))]
        HX = Int.(c.HX); HZ = Int.(c.HZ)
        n_data = 25
        code_title = "Rotated Surface d=5 [[25,1,5]] (49/64 Sites across 4× 4×4 Chiplets)"
    else # pg24_64: PG(2,4) [[22,2,6]] = EXACTLY 64/64 sites!
        c = QE.projective(4) # 22 data + 21 X checks + 21 Z checks = 64 lanes!
        data_sites = collect(0:21)
        az_sites   = collect(22:42)
        ax_sites   = collect(43:63)
        HX = Int.(c.HX); HZ = Int.(c.HZ)
        n_data = 22
        code_title = "Projective-Plane PG(2,4) [[22,2,6]] (64/64 Sites across 4× 4×4 Chiplets!)"
    end

    fault_idx = clamp(fault_idx, 1, n_data)
    eX = zeros(Int, n_data); eZ = zeros(Int, n_data)
    if fault_type == "X"; eX[fault_idx] = 1
    elseif fault_type == "Z"; eZ[fault_idx] = 1
    elseif fault_type == "Y" || fault_type == "ERASURE"; eX[fault_idx] = 1; eZ[fault_idx] = 1
    end

    sZ = [mod(sum(HZ[r, j] * eX[j] for j in 1:n_data), 2) for r in axes(HZ, 1)]
    sX = [mod(sum(HX[r, j] * eZ[j] for j in 1:n_data), 2) for r in axes(HX, 1)]

    # Single-error / erasure exact localization by column match on HZ (for X) and HX (for Z)
    find_col(H, syn) = all(==(0), syn) ? 0 : something(findfirst(j -> all(H[r, j] == syn[r] for r in axes(H, 1)), 1:n_data), 0)
    dec_x = fault_type == "ERASURE" ? fault_idx : find_col(HZ, sZ)
    dec_z = fault_type == "ERASURE" ? fault_idx : find_col(HX, sX)
    # Surface d=5 boundary data qubits may have weight-1 syndrome uniquely identifying them; verify exact recovery!
    corrX = zeros(Int, n_data); corrZ = zeros(Int, n_data)
    dec_x > 0 && (corrX[dec_x] = 1); dec_z > 0 && (corrZ[dec_z] = 1)
    logical_preserved = (eX == corrX) && (eZ == corrZ)
    fault_site = fault_type == "NONE" ? -1 : data_sites[fault_idx]
    corr_site  = dec_x > 0 ? data_sites[dec_x] : (dec_z > 0 ? data_sites[dec_z] : -1)
    lat_ns = code_name == "surface_d5_64" ? 112.0 : 145.0
    action = fault_type == "NONE" ? "All $(length(sZ)+length(sX)) inter-chiplet stabilizers clean (syndrome = 0)" :
             "7nm FD-SOI 2-Tier Decoder ($(round(Int, lat_ns)) ns): localized $(fault_type) fault on d[$(fault_idx-1)] (Chiplet C$(_chiplet_of(fault_site)), site s$(fault_site)) → 0-cost Pauli-frame fix!"

    # Build compact animated event stream across the 4 chiplets!
    ev = Dict{String,Any}[]
    cyc = 0
    add_ev!(tag, typ, l1, l2, tile, tr, ph, res, desc) = begin
        dac = Main.QPUClock.dac16(ph)
        push!(ev, Dict(
            "idx" => length(ev) + 1, "cycle" => cyc, "time_ns" => Float64(cyc),
            "type" => typ, "phase_tag" => tag, "lane" => l1, "lane2" => l2,
            "node" => l1 >= 0 ? l1 + 1 : 0, "node2" => l2 >= 0 ? l2 + 1 : 0,
            "tile" => tile, "try" => tr, "phase_rad" => round(ph; digits = 4),
            "dac" => Int(dac), "dac_hex" => @sprintf("0x%04X", dac),
            "result" => res, "step" => 0, "desc" => desc
        ))
    end

    for (i, s) in enumerate(data_sites)
        add_ev!("INIT", "NODE", s, -1, -1, 3, 0.0, 0, "Data d[$(i-1)] active on C$(_chiplet_of(s)) site s$(s)")
    end
    cyc += 3
    for (i, s) in enumerate(az_sites); add_ev!("INIT", "NODE", s, -1, -1, 4, 0.0, 0, "Init Z-check az[$(i-1)] on C$(_chiplet_of(s)) s$(s)"); end
    for (i, s) in enumerate(ax_sites); add_ev!("INIT", "NODE", s, -1, -1, 4, 0.0, 0, "Init X-check ax[$(i-1)] on C$(_chiplet_of(s)) s$(s)"); end
    cyc += 4

    if fault_type != "NONE"
        add_ev!("QEC", "FAULT", fault_site, -1, -1, 0, 0.0, 1,
                "INJECTED $(fault_type) FAULT on d[$(fault_idx-1)] at Chiplet C$(_chiplet_of(fault_site)) site s$(fault_site)!")
        cyc += 5
    end

    # Stabilizer extraction: batch checks in parallel rounds so animation runs crisply (~60 cycles)
    seam_cnt = 0; intra_cnt = 0
    for (r, anc) in enumerate(az_sites)
        for j in 1:n_data
            HZ[r, j] == 1 || continue
            ds = data_sites[j]
            is_s = _chiplet_of(ds) != _chiplet_of(anc)
            is_s ? (seam_cnt += 1) : (intra_cnt += 1)
            add_ev!("PROCESS", "LINK", ds, anc, r % 24, 1, π / 2, 0,
                    "Z-check #$(r-1): $(is_s ? "OCS SEAM" : "local") link s$(ds)→s$(anc)")
            add_ev!("PROCESS", "HERALD", ds, anc, r % 24, 1, π / 2, 128,
                    "Z-check #$(r-1) heralded CZ s$(ds)↔s$(anc)")
        end
        cyc += 2
    end
    for (r, anc) in enumerate(ax_sites)
        for j in 1:n_data
            HX[r, j] == 1 || continue
            ds = data_sites[j]
            is_s = _chiplet_of(ds) != _chiplet_of(anc)
            is_s ? (seam_cnt += 1) : (intra_cnt += 1)
            add_ev!("PROCESS", "LINK", anc, ds, (r + 12) % 24, 1, π / 2, 0,
                    "X-check #$(r-1): $(is_s ? "OCS SEAM" : "local") link s$(anc)→s$(ds)")
            add_ev!("PROCESS", "HERALD", anc, ds, (r + 12) % 24, 1, π / 2, 128,
                    "X-check #$(r-1) heralded CZ s$(anc)↔s$(ds)")
        end
        cyc += 2
    end

    for (r, anc) in enumerate(az_sites)
        add_ev!("READOUT", "READZ", anc, -1, anc, 1, 0.0, 0, "SNSPD read Z-ancilla az[$(r-1)] (s$(anc))")
    end
    for (r, anc) in enumerate(ax_sites)
        add_ev!("READOUT", "PHASE", anc, -1, anc, 1, 0.0, 0, "ReadTile H-basis for X-ancilla ax[$(r-1)] (s$(anc))")
    end
    cyc += 4
    for (r, anc) in enumerate(az_sites)
        add_ev!("READOUT", "CLICKZ", anc, -1, anc, 1, 0.0, sZ[r], "sZ[$(r-1)]=$(sZ[r]) on C$(_chiplet_of(anc)) s$(anc)")
    end
    for (r, anc) in enumerate(ax_sites)
        add_ev!("READOUT", "CLICK", anc, -1, anc, 1, 0.0, sX[r], "sX[$(r-1)]=$(sX[r]) on C$(_chiplet_of(anc)) s$(anc)")
    end
    cyc += 5
    add_ev!("QEC", "QEC_DECODE", corr_site, -1, -1, 0, 0.0, logical_preserved ? 1 : 0, action)
    cyc += 4
    if corr_site >= 0 && logical_preserved
        add_ev!("QEC", "QEC_FIX", corr_site, -1, -1, 0, 0.0, 1,
                "Pauli-frame recovery applied at C$(_chiplet_of(corr_site)) s$(corr_site) — logical codeblock preserved ✓")
    end

    site_roles = Dict{String,Any}()
    qlabels = fill("", 64)
    for (i, s) in enumerate(data_sites); site_roles[string(s)] = "data"; qlabels[s + 1] = "d[$(i-1)]"; end
    for (i, s) in enumerate(az_sites);   site_roles[string(s)] = "az";   qlabels[s + 1] = "az[$(i-1)]"; end
    for (i, s) in enumerate(ax_sites);   site_roles[string(s)] = "ax";   qlabels[s + 1] = "ax[$(i-1)]"; end

    checks = Dict{String,Any}[]
    for r in axes(HZ, 1)
        push!(checks, Dict("kind" => "Z", "index" => r - 1, "anc_site" => az_sites[r],
                           "support_sites" => [data_sites[j] for j in 1:n_data if HZ[r, j] == 1], "syndrome" => sZ[r]))
    end
    for r in axes(HX, 1)
        push!(checks, Dict("kind" => "X", "index" => r - 1, "anc_site" => ax_sites[r],
                           "support_sites" => [data_sites[j] for j in 1:n_data if HX[r, j] == 1], "syndrome" => sX[r]))
    end

    Dict(
        "ok" => true, "scale_mode" => "cluster_64", "n_sites" => 64, "n_chiplets" => 4,
        "code" => code_name, "title" => code_title, "topology" => topology,
        "data_sites" => data_sites, "az_sites" => az_sites, "ax_sites" => ax_sites,
        "site_roles" => site_roles, "qlabels_by_site" => qlabels,
        "fault_type" => fault_type, "fault_data_idx" => fault_idx, "fault_site" => fault_site,
        "syndrome_Z" => sZ, "syndrome_X" => sX, "decoded_site" => corr_site,
        "decoder_latency_ns" => lat_ns, "decoder_action" => action,
        "logical_preserved" => logical_preserved, "can_correct" => true,
        "intra_checks" => intra_cnt, "seam_checks" => seam_cnt,
        "seam_pct" => round(100.0 * seam_cnt / max(intra_cnt + seam_cnt, 1); digits = 1),
        "checks" => checks, "total_cycles" => cyc + 2, "events" => ev
    )
end

# ------------------------------------------------------------------ (1) CRITICAL TECHNICAL AUDIT
"""Brutally honest quantitative audit of PRAMATRA QPU:
  - Photon loss vs QEC threshold gap (exact guarded_link & erased_node calculations)
  - Sign-error & assembly-merge wall (v1 13-merge vs v2 deterministic TLS emitter & distillation trap)
  - Operational efficiency (raw photons/CZ, photons/QEC-round, logical clock rate)
  - Physical vs Logical Qubit accounting from 16 -> 64 -> 288 -> 4,368 -> 8,736 physical sites."""
function pramatra_critical_audit()
    QE = Main.QPUQEC

    # 1. Exact per-photon loss survival sweep (computed live from src/qpuqec.jl!)
    eps_points = [
        (0.005,  "Future Ultra-Low-Loss Target (99.6% SNSPD + 0.01 dB/m SiN)"),
        (0.010,  "PRAMATRA QEC Below-Threshold Spec (1.0% end-to-end)"),
        (0.020,  "Margin Edge (~2.0% — guarded-leaf bridge starts saturating)"),
        (0.0655, "Current Best Design: All-On-Chip Si₃N₄ Spiral (pgocs_sin)"),
        (0.0807, "Current Design: 4-Stage WINC PG-OCS + Fiber (pgocs_target)"),
        (0.1182, "Published Parts Today: 4×4 Grid (arXiv 2404.17570)"),
        (0.6180, "Benchtop <\$20k 810 nm Si-SPAD Prototype (proto_810nm)"),
    ]
    loss_sweep = map(eps_points) do (eps, lbl)
        # Direct unguarded node (4 links, 6 spares/link = 25 photons): survival = 1 - erased_node
        surv_direct = 1.0 - QE.erased_node(eps, 4; spare = 6)
        # Guarded 50% leaf bridge (k=6, m=3, p=0.5, 2 photons): per-end bridge survival
        surv_g50    = QE.guarded_link(eps; k = 6, m = 3, p_succ = 0.50, fusion_photons = 2)
        # Grice 75% boosted guarded leaf (k=5, m=3, p=0.75, 4 photons): per-end bridge survival
        surv_g75    = QE.guarded_link(eps; k = 5, m = 3, p_succ = 0.75, fusion_photons = 4)
        # Full node survival (degree 4 check node + own photon) under Grice 75%:
        node_surv_g75 = (1.0 - eps) * surv_g75^4
        status = eps <= 0.012 ? "PASS (Below QEC Threshold)" :
                 eps <= 0.025 ? "MARGINAL (High Overhead)" :
                 eps <= 0.15  ? "FAILS QEC (Gap: $(round(eps/0.01; digits=1))× too lossy!)" :
                                "2-Photon NISQ Only"
        Dict(
            "eps_pct" => round(100 * eps; digits = 2),
            "label" => lbl,
            "direct_node_surv_pct" => round(100 * surv_direct; digits = 2),
            "guarded50_link_pct" => round(100 * surv_g50; digits = 2),
            "grice75_link_pct" => round(100 * surv_g75; digits = 2),
            "grice75_deg4_node_pct" => round(100 * node_surv_g75; digits = 2),
            "status" => status
        )
    end

    # 2. Sign-error, assembly-merge & optical seam audit (exact verified runs from results/pramatra/scaleout.txt!)
    sign_seam_findings = [
        Dict("regime" => "v1 Linear-Optical GHZ-3 (13 merges/link, V=0.995, flag=0)",
             "d3" => 0.421, "d5" => 0.499, "d7" => 0.493, "verdict" => "FAILS — 25× above threshold (coin flip!)"),
        Dict("regime" => "v2 Grice 75% + Deterministic TLS Emitter (1 merge/link, V=0.995, flag=0)",
             "d3" => 0.046, "d5" => 0.043, "d7" => 0.035, "verdict" => "MARGINAL — needs flagging ≥80% or V ≥ 0.9995"),
        Dict("regime" => "v2 Grice 75% + TLS Emitter (1 merge, V=0.995, flag=80%)",
             "d3" => 0.021, "d5" => 0.010, "d7" => 0.002, "verdict" => "PASS — exponential suppression with distance!"),
        Dict("regime" => "Multi-Chip Direct Fiber Seam (5.4% seam loss, merge=1e-4)",
             "d3" => 0.028, "d5" => 0.053, "d7" => 0.083, "verdict" => "FAILS — direct fiber seam destroys scaling!"),
        Dict("regime" => "Multi-Chip Heralded PG-OCS Seam (5.4% seam loss, merge=1e-4)",
             "d3" => 0.028, "d5" => 0.024, "d7" => 0.011, "verdict" => "PASS — heralding turns seam loss into retry delay"),
        Dict("regime" => "Multi-Chip 2-to-1 Distilled PG-OCS (even at 37% fiber loss!, merge=1e-4)",
             "d3" => 0.029, "d5" => 0.022, "d7" => 0.007, "verdict" => "PASS — matches monolithic chip, IF V ≥ 0.9998 (fails at V=0.995!)"),
    ]

    # 3. Operational efficiency (photons, cycles, logical clock)
    efficiency = [
        Dict("unit" => "Single Native CZ Link (Direct 50%, leaf=0)",
             "photons" => 5, "cycles_1GHz" => 12, "rate_MHz" => 83.3, "loss_tol" => "0% (1 loss kills run)"),
        Dict("unit" => "Single Native CZ Link (Guarded 50%, k=6, m=3)",
             "photons" => 38, "cycles_1GHz" => 24, "rate_MHz" => 41.7, "loss_tol" => "Leaf-loss tolerant (~1%)"),
        Dict("unit" => "Single Native CZ Link (Grice 75% Boosted, k=5, m=3)",
             "photons" => 40, "cycles_1GHz" => 20, "rate_MHz" => 50.0, "loss_tol" => "99.90% 1-batch herald (needs PNR!)"),
        Dict("unit" => "Steane [[7,1,3]] Full QEC Round (13 lanes, 1 chiplet)",
             "photons" => 960, "cycles_1GHz" => 160, "rate_MHz" => 6.25, "loss_tol" => "d=3 (1 Pauli or 2 erasures)"),
        Dict("unit" => "Rotated Surface d=5 Round (49 lanes, 4 chiplets)",
             "photons" => 3920, "cycles_1GHz" => 220, "rate_MHz" => 4.55, "loss_tol" => "d=5 (20% OCS seams)"),
        Dict("unit" => "Bivariate Bicycle [[144,12,12]] Round (288 lanes, 18 chiplets)",
             "photons" => 34560, "cycles_1GHz" => 260, "rate_MHz" => 3.85, "loss_tol" => "2,880 ph/logical-q (4× better than Surf d=9!)"),
    ]

    # 4. Honest Physical vs Logical Qubit Accounting (16 -> 64 -> 288 -> 4,368 -> 8,736)
    phys_vs_log = [
        Dict("scale" => "1 × (4×4) Native Die", "chiplets" => 1, "phys_sites" => 16,
             "code" => "Unencoded NISQ / [[4,2,2]] / Steane [[7,1,3]]",
             "logical_q" => "0 (NISQ) · 2 (d=2 det) · 1 (d=3 FT)", "distance" => 3,
             "phys_per_log" => "13 : 1 (+3 spare)", "interconnect" => "Intra-chip 24 NN edges or 16-port WINC"),
        Dict("scale" => "4 × (4×4) Quad Cluster (64Q)", "chiplets" => 4, "phys_sites" => 64,
             "code" => "4× Steane [[7,1,3]] (transversal CNOT)",
             "logical_q" => "4 logical qubits (d=3)", "distance" => 3,
             "phys_per_log" => "13 : 1 (+12 seam buffers)", "interconnect" => "2×2 Torus OR Dhillon–Karmarkar PG-OCS"),
        Dict("scale" => "4 × (4×4) Quad Cluster (64Q)", "chiplets" => 4, "phys_sites" => 64,
             "code" => "Rotated Surface d=5 [[25,1,5]]",
             "logical_q" => "1 logical qubit (d=5)", "distance" => 5,
             "phys_per_log" => "49 : 1 (+15 spare)", "interconnect" => "2×2 Torus (20% seams) or DK-OCS"),
        Dict("scale" => "4 × (4×4) Quad Cluster (64Q)", "chiplets" => 4, "phys_sites" => 64,
             "code" => "Projective-Plane PG(2,4) [[22,2,6]]",
             "logical_q" => "2 logical qubits (d=6)", "distance" => 6,
             "phys_per_log" => "32 : 1 (exact 64/64 fit!)", "interconnect" => "REQUIRES Heralded/Distilled DK-OCS (56% seams)"),
        Dict("scale" => "21 × (4×4) PG(2,4) Plane", "chiplets" => 21, "phys_sites" => 336,
             "code" => "Bivariate Bicycle [[144,12,12]] (18 chips + 3 spare)",
             "logical_q" => "12 logical qubits (d=12)", "distance" => 12,
             "phys_per_log" => "24 : 1 (288/12 lanes)", "interconnect" => "Dhillon–Karmarkar PG(2,4) Torus Z₃×Z₇ (1 hop)"),
        Dict("scale" => "91 × (4×4) PG(2,9) Plane", "chiplets" => 91, "phys_sites" => 1456,
             "code" => "5× Bicycle [[144,12,12]] (90 chips + 1 spare)",
             "logical_q" => "60 logical qubits (d=12)", "distance" => 12,
             "phys_per_log" => "24 : 1", "interconnect" => "Dhillon–Karmarkar PG(2,9) Torus Z₇×Z₁₃ (1 hop)"),
        Dict("scale" => "273 × (4×4) PG(2,16) Plane", "chiplets" => 273, "phys_sites" => 4368,
             "code" => "15× Bicycle [[144,12,12]] (270 chips + 3 spare)",
             "logical_q" => "180 logical qubits (d=12)", "distance" => 12,
             "phys_per_log" => "24 : 1", "interconnect" => "Dhillon–Karmarkar PG(2,16) 3D Torus Z₃×Z₇×Z₁₃"),
        Dict("scale" => "364–546 × (4×4) Full FT Machine", "chiplets" => 546, "phys_sites" => 8736,
             "code" => "256 Logical Data + 15-to-1 Magic-State T-Factories",
             "logical_q" => "256+ FT logical qubits (d=12)", "distance" => 12,
             "phys_per_log" => "~34 : 1 (incl. T-factories!)", "interconnect" => "PG(2,16)×2 (546 chiplets, 1 optical hub hop)"),
    ]

    # 5. Top 5 Engineering Risks & Exact Closure Specs
    hard_truths = [
        Dict("rank" => 1, "severity" => "CRITICAL", "title" => "6.5× Optical Loss Gap (6.55% Current vs ≤1.0% QEC Target)",
             "detail" => "Even our all-on-chip Si₃N₄ spiral design loses 6.55% per link photon (2.0% SNSPD + 2.9% 4-stage WINC + 1.7% spiral), vs ≤1.0% needed for exponential QEC suppression. Closing this demands ≥99.3% wg-SNSPDs, ≤0.01 dB/m Si₃N₄ spirals, and heralded inter-chiplet seams."),
        Dict("rank" => 2, "severity" => "CRITICAL", "title" => "Linear-Optical GHZ-3 Assembly Sign Errors Exceed Threshold by 25×",
             "detail" => "Building 3-photon guarded leaves via linear optics accumulates 5–13 HOM merges/link. At V=0.995, surface-code error hits ~50%. You MUST either switch to deterministic TLS spin-photon emitters (merges=1, ¹⁶⁷Er³⁺:LiNbO₃ / quantum dots) OR push HOM visibility to V ≥ 0.9995 with ≥80% error flagging."),
        Dict("rank" => 3, "severity" => "HIGH", "title" => "True Photon-Number-Resolving (PNR) Detectors Are Mandatory for Grice 75%",
             "detail" => "148 of 218 Grice click patterns place ≥2 photons on one detector. Standard click/no-click SNSPDs collapse Grice success from 75% to <28%. TES or ≥8-pixel interleaved PNR-SNSPDs are required."),
        Dict("rank" => 4, "severity" => "HIGH", "title" => "Distillation Trap at V=0.995 & Direct Seam Catastrophe",
             "detail" => "Direct fiber seams at 5.4% loss break surface code scaling (d=3→7: 2.8%→8.3%) and destroy QLDPC codes (99.6% failure!). Heralded PG-OCS seams fix loss, but 2-to-1 Bell distillation ONLY helps once local gate visibility exceeds V ≥ 0.9998 (otherwise distillation's own local gates inject net error!)."),
        Dict("rank" => 5, "severity" => "MEDIUM", "title" => "Physical vs Logical Overhead & Magic-State T-Factory Footprint",
             "detail" => "One 4×4 chip (16 physical sites) holds ONLY 1 distance-3 logical qubit (Steane [[7,1,3]]). Reaching 256 fault-tolerant distance-12 logical qubits + magic-state T-factories requires ~24–34 physical sites/logical qubit = 5,824–8,736 physical sites (364–546 chiplets) via high-rate Bicycle QLDPC + Dhillon–Karmarkar OCS."),
    ]

    Dict(
        "loss_sweep" => loss_sweep,
        "sign_seam" => sign_seam_findings,
        "efficiency" => efficiency,
        "phys_vs_log" => phys_vs_log,
        "hard_truths" => hard_truths
    )
end

# ------------------------------------------------------------------ (3) LARGE-SCALE TORUS & DHILLON-KARMARKAR PG(2,q) OCS
const _FDTD_OCS_BUDGET = Main.PGOCS.Budget(
    il_fiber = 0.10, il_mzi = 0.014, il_x_hub = 0.0016, il_x_long = 0.0016,
    alpha_dev = 0.05, alpha_long = 0.05, l_stage = 250.0, w_cell = 20.0, fill = 0.45
)

function _build_scaleout_catalog()
    PG = Main.PGOCS
    rows = Dict{String,Any}[]

    # A. Multi-Dimensional Torus Networks (2D, 3D, 4D)
    torus_specs = [
        ("torus_2d_2x2",     "2D Torus (2×2 chiplets)",      2, 2),
        ("torus_2d_4x4",     "2D Torus (4×4 chiplets)",      4, 2),
        ("torus_2d_8x8",     "2D Torus (8×8 chiplets)",      8, 2),
        ("torus_3d_4x4x4",   "3D Torus (4×4×4 chiplets)",    4, 3),
        ("torus_3d_6x6x6",   "3D Torus (6×6×6 chiplets)",    6, 3),
        ("torus_4d_4x4x4x4", "4D Torus (4×4×4×4 chiplets)",  4, 4),
    ]
    for (id, name, k, d) in torus_specs
        tm = PG.torus_network_metrics(k, d)
        chiplets = tm.nodes
        phys_q = 16 * chiplets
        # Worst-case optical seam hops = diameter; each inter-chiplet hop adds ~0.35 dB (2 facets + switch + crossing)
        worst_il = round(tm.diameter * 0.35; digits = 2)
        log_d12 = max(0, (chiplets ÷ 18) * 12)
        log_d3  = chiplets # 1 Steane per chiplet
        push!(rows, Dict(
            "id" => id, "family" => "Torus ($(d)D)", "name" => name,
            "chiplets" => chiplets, "phys_sites" => phys_q,
            "logical_d3" => log_d3, "logical_d12" => log_d12,
            "degree" => tm.degree, "diameter_hops" => tm.diameter,
            "torus_embed" => join(fill(string(k), d), "×"),
            "baer_subplanes" => "—",
            "worst_il_dB" => worst_il, "non_blocking" => false,
            "qldpc_fit" => tm.diameter <= 2 ? "Local only" : "High SWAP / multi-hop penalty ($(tm.diameter) hops!)"
        ))
    end

    # B. Dhillon-Karmarkar Projective-Plane PG(2,q) OCS Family (exact PGOCS calculations!)
    dk_specs = [
        ("dk_pg2",   2, 1, "Dhillon–Karmarkar PG(2,2) Fano OCS"),
        ("dk_pg4",   4, 1, "Dhillon–Karmarkar PG(2,4) Folded Torus Z₃×Z₇"),
        ("dk_pg5x5", 5, 5, "Palomar-Class PG(2,5)×5 (155→136 Ports)"),
        ("dk_pg8",   8, 1, "Dhillon–Karmarkar PG(2,8) Cyclic Plane"),
        ("dk_pg9",   9, 1, "Dhillon–Karmarkar PG(2,9) Folded Torus Z₇×Z₁₃"),
        ("dk_pg9x4", 9, 4, "Dhillon–Karmarkar PG(2,9)×4 (364 Chiplets)"),
        ("dk_pg16",  16, 1, "Hyper-Scale PG(2,16) 3D CRT Torus Z₃×Z₇×Z₁₃"),
        ("dk_pg16x2",16, 2, "Hyper-Scale PG(2,16)×2 (546 Chiplets, 256+ FT)"),
    ]
    for (id, q, g, name) in dk_specs
        P = PG.Plane(q)
        n = P.n
        td = PG.torus_dims(n)
        inc = PG.incidence_metrics(q; lanes = g)
        chiplets = id == "dk_pg5x5" ? 136 : n * g
        phys_q = 16 * chiplets
        log_d3 = chiplets
        log_d12 = (chiplets ÷ 18) * 12

        # Exact worst insertion loss via folded-torus layout when 2 coprime factors (q=4, 9), else analytic incidence stages
        worst_il = if length(td) == 2 && q <= 9 && g == 1
            F = PG.Fabric(q; g = 1, hub = :sas)
            xmat, lmat = PG.torus_layout(F; dims = Tuple(td), fold = true)
            fp = PG.footprint(F, _FDTD_OCS_BUDGET)
            pitch_mm = max(0.3, fp.hub_side_mm * 1.4)
            IL = PG.il_matrix_layout(F, _FDTD_OCS_BUDGET, nothing, xmat, lmat .* pitch_mm)
            round(maximum(IL); digits = 2)
        else
            # 2 * il_fiber + stages * il_mzi + crossings/propagation estimate
            round(0.20 + (2 * inc.stages + 2) * 0.014 + 0.002 * (q + 1)^2 * 0.15; digits = 2)
        end

        r_sq = isqrt(q)
        baer_str = (r_sq * r_sq == q) ? "$(q - r_sq + 1) × PG(2,$(r_sq))" : "— (non-square q)"
        push!(rows, Dict(
            "id" => id, "family" => "Dhillon–Karmarkar OCS", "name" => name,
            "q" => q, "g" => g, "plane_n" => n,
            "chiplets" => chiplets, "phys_sites" => phys_q,
            "logical_d3" => log_d3, "logical_d12" => log_d12,
            "degree" => q + 1, "diameter_hops" => 1,
            "torus_embed" => length(td) >= 2 ? join(["Z$(m)" for m in td], " × ") : "Ring Z$(n)",
            "baer_subplanes" => baer_str,
            "worst_il_dB" => worst_il, "non_blocking" => true,
            "diff_set" => P.D,
            "qldpc_fit" => "Strict-sense non-blocking · 1 optical hop · 0 SWAPs!"
        ))
    end
    rows
end

"""Interactive large-scale Torus & Dhillon-Karmarkar PG(2,q) OCS route & visualization payload.
Computes exact projective-plane line incidence (`PGOCS.line_through`, `points_on_line`, `baer_cosets`,
`torus_coords`, `torus_layout`) side-by-side against multi-hop Torus shortest-path routing!"""
function _to_int(v, default::Int)
    v isa Number && return round(Int, Float64(v))
    x = tryparse(Float64, string(v))
    x === nothing ? default : round(Int, x)
end

function pramatra_scaleout_fabric(req::AbstractDict = Dict{String,Any}())
    PG = Main.PGOCS
    fabric_id = string(get(req, "fabric", "dk_pg4"))
    src_in = _to_int(get(req, "src", 0), 0)
    dst_in = _to_int(get(req, "dst", 11), 11)

    catalog = _build_scaleout_catalog()

    # Interactive topology visualizer payload
    viz = if fabric_id in ("dk_pg4", "dk_pg9", "dk_pg2", "dk_pg5")
        q = fabric_id == "dk_pg2" ? 2 : fabric_id == "dk_pg4" ? 4 : fabric_id == "dk_pg5" ? 5 : 9
        P = PG.Plane(q)
        n = P.n
        td = PG.torus_dims(n)
        src = mod(src_in, n)
        dst = mod(dst_in, n)
        dst == src && (dst = mod(src + 1, n))

        # Exact unique projective line k = line_through(P, src, dst) (Dhillon-Karmarkar O(1) lookup!)
        hub_line = PG.line_through(P, src, dst)
        line_pts = PG.points_on_line(P, hub_line)

        # Coordinates on CRT folded torus Z_a x Z_b (for q=4 -> 3x7, q=9 -> 7x13) or cyclic ring (q=2,5)
        is_2d_torus = length(td) == 2
        rows_t = is_2d_torus ? td[1] : 1
        cols_t = is_2d_torus ? td[2] : n

        # Compute Baer subplane cosets when q is a square (q=4 -> 3 cosets of size 7; q=9 -> 7 cosets of size 13!)
        baer_of = fill(0, n)
        r_sq = isqrt(q)
        baer_cosets_list = Vector{Int}[]
        if r_sq * r_sq == q
            baer_cosets_list = PG.baer_cosets(P)
            for (ci, coset) in enumerate(baer_cosets_list), pt in coset
                baer_of[pt + 1] = ci - 1
            end
        end

        nodes = map(0:(n - 1)) do i
            if is_2d_torus
                c_t = PG.torus_coords(i, td)
                Dict("id" => i, "r" => c_t[1], "c" => c_t[2],
                     "fold_r" => PG.fold_position(c_t[1], td[1]),
                     "fold_c" => PG.fold_position(c_t[2], td[2]),
                     "baer" => baer_of[i + 1],
                     "on_line" => (i in line_pts),
                     "is_hub" => (i == hub_line))
            else
                Dict("id" => i, "r" => 0, "c" => i, "fold_r" => 0, "fold_c" => i,
                     "baer" => 0, "on_line" => (i in line_pts), "is_hub" => (i == hub_line))
            end
        end

        # Compare against multi-hop Torus path on the SAME grid Z_a x Z_b (or ring Z_n)!
        torus_path = Int[src]
        if is_2d_torus
            r0, c0 = PG.torus_coords(src, td)
            r1, c1 = PG.torus_coords(dst, td)
            dr = PG.ring_offset(r1 - r0, td[1])
            dc = PG.ring_offset(c1 - c0, td[2])
            rr, cc = r0, c0
            for _ in 1:abs(dr)
                rr = mod(rr + sign(dr), td[1])
                push!(torus_path, PG.torus_index((rr, cc), td))
            end
            for _ in 1:abs(dc)
                cc = mod(cc + sign(dc), td[2])
                push!(torus_path, PG.torus_index((rr, cc), td))
            end
        else
            d_ring = PG.ring_offset(dst - src, n)
            cur = src
            for _ in 1:abs(d_ring)
                cur = mod(cur + sign(d_ring), n)
                push!(torus_path, cur)
            end
        end

        # Exact folded-torus optical IL for this connection
        dk_il_dB = if is_2d_torus
            F = PG.Fabric(q; g = 1, hub = :sas)
            xmat, lmat = PG.torus_layout(F; dims = Tuple(td), fold = true)
            fp = PG.footprint(F, _FDTD_OCS_BUDGET)
            IL = PG.il_matrix_layout(F, _FDTD_OCS_BUDGET, nothing, xmat, lmat .* max(0.3, fp.hub_side_mm * 1.4))
            round(IL[src + 1, dst + 1]; digits = 3)
        else
            round(0.20 + 2 * PG.incidence_metrics(q).stages * 0.014 + 0.06; digits = 3)
        end
        torus_hops = length(torus_path) - 1
        torus_il_dB = round(torus_hops * 0.35; digits = 3)

        Dict(
            "kind" => "dk_plane", "fabric" => fabric_id, "q" => q, "n" => n,
            "is_2d_torus" => is_2d_torus, "rows" => rows_t, "cols" => cols_t,
            "torus_dims" => td, "diff_set" => P.D,
            "src" => src, "dst" => dst,
            "hub_line" => hub_line, "line_points" => line_pts,
            "dk_hops" => 1, "dk_il_dB" => dk_il_dB,
            "torus_path" => torus_path, "torus_hops" => torus_hops, "torus_il_dB" => torus_il_dB,
            "baer_count" => length(baer_cosets_list),
            "nodes" => nodes,
            "summary" => "PG(2,$(q)) connects Chiplet #$(src) ↔ Chiplet #$(dst) in 1 single optical hop via unique Hub/Line L$(hub_line) = {$(join(line_pts, ','))} ($(dk_il_dB) dB, 0 SWAPs), vs $(torus_hops) multi-hop Torus steps ($(torus_il_dB) dB)!"
        )
    else
        # 2D (8x8 = 64 chiplets = 1,024 qubits) or 3D Torus (4x4x4 = 64 chiplets = 1,024 qubits)
        is_3d = fabric_id == "torus_3d_4x4x4"
        k = is_3d ? 4 : 8
        n = is_3d ? 64 : 64
        src = mod(src_in, n)
        dst = mod(dst_in, n)
        dst == src && (dst = mod(src + 21, n))

        coords3(i) = (i ÷ 16, (i ÷ 4) % 4, i % 4)
        idx3(z, r, c) = mod(z, 4) * 16 + mod(r, 4) * 4 + mod(c, 4)
        coords2(i) = (i ÷ 8, i % 8)
        idx2(r, c) = mod(r, 8) * 8 + mod(c, 8)

        path = Int[src]
        if is_3d
            z0, r0, c0 = coords3(src); z1, r1, c1 = coords3(dst)
            dz = PG.ring_offset(z1 - z0, 4); dr = PG.ring_offset(r1 - r0, 4); dc = PG.ring_offset(c1 - c0, 4)
            zz, rr, cc = z0, r0, c0
            for _ in 1:abs(dz); zz = mod(zz + sign(dz), 4); push!(path, idx3(zz, rr, cc)); end
            for _ in 1:abs(dr); rr = mod(rr + sign(dr), 4); push!(path, idx3(zz, rr, cc)); end
            for _ in 1:abs(dc); cc = mod(cc + sign(dc), 4); push!(path, idx3(zz, rr, cc)); end
        else
            r0, c0 = coords2(src); r1, c1 = coords2(dst)
            dr = PG.ring_offset(r1 - r0, 8); dc = PG.ring_offset(c1 - c0, 8)
            rr, cc = r0, c0
            for _ in 1:abs(dr); rr = mod(rr + sign(dr), 8); push!(path, idx2(rr, cc)); end
            for _ in 1:abs(dc); cc = mod(cc + sign(dc), 8); push!(path, idx2(rr, cc)); end
        end
        nodes = [is_3d ? Dict("id" => i, "z" => coords3(i)[1], "r" => coords3(i)[2], "c" => coords3(i)[3]) :
                         Dict("id" => i, "z" => 0, "r" => coords2(i)[1], "c" => coords2(i)[2]) for i in 0:(n - 1)]
        hops = length(path) - 1
        Dict(
            "kind" => is_3d ? "torus_3d" : "torus_2d", "fabric" => fabric_id, "k" => k, "n" => n,
            "rows" => is_3d ? 4 : 8, "cols" => is_3d ? 4 : 8, "layers" => is_3d ? 4 : 1,
            "src" => src, "dst" => dst,
            "torus_path" => path, "torus_hops" => hops, "torus_il_dB" => round(hops * 0.35; digits = 3),
            "dk_hops" => 1, "dk_il_dB" => 0.31,
            "nodes" => nodes,
            "summary" => "$(is_3d ? "3D Torus 4×4×4" : "2D Torus 8×8") (64 chiplets = 1,024 sites): Chiplet #$(src) → #$(dst) requires $(hops) multi-hop optical seam steps ($(round(hops*0.35; digits=2)) dB), whereas a Dhillon–Karmarkar PG(2,8) OCS connects them in 1 single hop (~0.31 dB)!"
        )
    end

    Dict("ok" => true, "catalog" => catalog, "viz" => viz)
end
