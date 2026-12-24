# Control core of the driver die of the protected projective-plane switch (photonic chip: ../gen_pic.py).
#
#   include("ocs_driver_core.jl")                    # defines juliaxls_design(out_dir; period_ns)
#   julia -t auto --project=~/GITHUB/bsc_julia run_driver_core.jl [rtl | flow | sta]
#
# The module is generated through JuliaXLS (Julia -> typed graph -> XLS IR -> Verilog). Pins: clk, rst_n and
#   sen, sdi     command port: while sen = 1 one bit of sdi is shifted in per clock, first bit first; the last
#                9 bits are the command, executed in the first clock with sen = 0
#                    op[2] a[3] b[3] x[1]
#                    op 0  connect port a -> port b      op 2  hub a of plane x has failed
#                    op 1  release the circuit into b    op 3  hub a of plane x is repaired
#   sdo          answer to the previous command, 10 bits, first bit in the first clock with sen = 1
#                    connect: ok plane hub[3] r1[2] r2[2] 0     release / repair: ok 0...
#                    failed hub: ok(no circuit lost) moved[3] lost[3] 000
#   busy         1 while the circuits of a failed hub are moved (7 clocks); commands are ignored
#   drv[237:0]   one bit per Mach-Zehnder cell, in the order gen_pic.py draws the cells; 1 sends the light to
#                the upper branch of the cell. Each bit goes to one 10 V output stage (hv_driver.spice).
#
# Route of a -> b in plane p (difference set D_p): delta = a - b, (d1, d2) the pair of D_p with d1 - d2 = delta,
# hub = a - d1, r1 = rank(d1), r2 = rank(d2). A new circuit takes the working plane 0 unless its hub there has
# failed; then plane 1. A hub that fails later: its circuits (at most q + 1) are moved to the other plane one
# per clock. A circuit is lost only if its hubs in both planes have failed. Only registers of the two ports and
# of the one hub of a circuit are written, so standing circuits are never disturbed.
using JuliaXLS
using JuliaXLS.MealyXLS
import JSON
using Printf, Random

const DRV_DIR = @__DIR__
const DRV_KERNELS = read(joinpath(DRV_DIR, "ocs_driver_kernels.jl"), String)
bitsfor(n::Int) = max(1, ndigits(max(n - 1, 1), base = 2))

"Geometry of the switch, from the summary the layout generator wrote."
function load_driver_cfg(path::AbstractString = joinpath(DRV_DIR, "..", "out", "pic_ocs_eo.json"))
    c = JSON.parsefile(path); n = Int(c["ports"]); planes = [Int.(d) for d in c["planes"]]; k = length(planes[1])
    (n == 7 && k == 3 && length(planes) == 2) || error("the command format of this core is fixed for PG(2,2) with two planes")
    cfg = (n = n, k = k, planes = planes, cells = Int(c["mzi_cells"]))
    length(cell_map(cfg)) == cfg.cells || error("cell map has $(length(cell_map(cfg))) cells, the layout $(cfg.cells)")
    cfg
end

"Route of a -> b in plane p (0-based): (hub, r1, r2), or nothing when a == b."
function drv_route(cfg, a::Int, b::Int, p::Int)
    D = cfg.planes[p+1]; delta = mod(a - b, cfg.n)
    for (r1, d1) in enumerate(D), (r2, d2) in enumerate(D)
        d1 != d2 && mod(d1 - d2, cfg.n) == delta && return (mod(a - d1, cfg.n), r1 - 1, r2 - 1)
    end
    nothing
end

# ------------------------------------------------------------------ the cells, in the order of gen_pic.py
"Cells of a binary tree over `leaves`, in drawing order (node, upper subtree, lower subtree): the leaves behind the upper branch."
function tree_cells(leaves::Vector{Int})
    length(leaves) == 1 && return Vector{Int}[]
    h = (length(leaves) + 1) ÷ 2
    [[leaves[h+1:end]]; tree_cells(leaves[h+1:end]); tree_cells(leaves[1:h])]
end
"Leaf that the cell bits `bits[off+1 ...]` of a tree select."
function tree_leaf(bits, off::Int, leaves::Vector{Int})
    length(leaves) == 1 && return leaves[1]
    h = (length(leaves) + 1) ÷ 2; hi = leaves[h+1:end]
    bits[off+1] ? tree_leaf(bits, off + 1, hi) : tree_leaf(bits, off + length(hi), leaves[1:h])
end
sel_leaves(cfg) = collect(0:2*cfg.k-1); hub_leaves(cfg) = collect(0:cfg.k-1)
off_in(cfg, a) = a * 2 * (2 * cfg.k - 1)
off_out(cfg, a) = off_in(cfg, a) + 2 * cfg.k - 1
off_dm(cfg, p, h, r) = cfg.n * 2 * (2 * cfg.k - 1) + ((p * cfg.n + h) * cfg.k + r) * 2 * (cfg.k - 1)
off_mx(cfg, p, h, r) = off_dm(cfg, p, h, r) + cfg.k - 1

"Every cell: (index, kind, where, leaves behind its upper branch). Index i is bit drv[i]."
function cell_map(cfg)
    cm = NamedTuple[]
    for a in 0:cfg.n-1
        for (kind, ) in (("input selector",), ("output selector",)), up in tree_cells(sel_leaves(cfg))
            push!(cm, (index = length(cm), kind = kind, port = a, plane = -1, hub = -1, terminal = -1, upper_leaves = up))
        end
    end
    for p in 0:1, h in 0:cfg.n-1, r in 0:cfg.k-1, kind in ("hub demux", "hub mux"), up in tree_cells(hub_leaves(cfg))
        push!(cm, (index = length(cm), kind = kind, port = -1, plane = p, hub = h, terminal = r, upper_leaves = up))
    end
    cm
end

"Follow the light of input port a through the cells `bits`: (output port, plane, hub), or nothing when it is blocked."
function trace(cfg, bits, a::Int)
    n, k = cfg.n, cfg.k
    l = tree_leaf(bits, off_in(cfg, a), sel_leaves(cfg)); p = l ÷ k; r1 = l % k
    h = mod(a - cfg.planes[p+1][r1+1], n)
    r2 = tree_leaf(bits, off_dm(cfg, p, h, r1), hub_leaves(cfg))
    tree_leaf(bits, off_mx(cfg, p, h, r2), hub_leaves(cfg)) == r1 || return nothing
    b = mod(h + cfg.planes[p+1][r2+1], n)
    tree_leaf(bits, off_out(cfg, b), sel_leaves(cfg)) == k * p + r2 || return nothing
    (b, p, h)
end

# ------------------------------------------------------------------ the machine
"The control core as one machine."
function build_driver_core(cfg; name::String = "ocs_driver_core")
    n, k = cfg.n, cfg.k; PW = bitsfor(n); SB = bitsfor(k); CW = 2 + 2PW + 1; RW = CW + 1
    m = Machine(name, DRV_KERNELS); S(x...) = Symbol(x...)
    one = MConst(1, 1); zero = MConst(0, 1); nC = MConst(n, PW)
    fit(sig, w) = (sw = signal_type(m, sig).w; sw >= w ? MSlice(sig, w - 1, 0) : MCat(MConst(0, w - sw), sig))
    uid = Ref(0); w!(fn, args...) = mlet!(m, S(:w, uid[] += 1), fn, args...)
    nm!(name, x) = mlet!(m, name, :latch, one, x, x)                                 # a name for a slice or a concatenation
    inv(x) = w!(:at, x, zero)
    function table(sel, selw, vals, w)                                               # vals[v + 1] when sel == v
        acc = MConst(vals[1], w)
        for v in 1:length(vals)-1
            vals[v+1] == vals[1] && continue
            acc = w!(:mux_sel, w!(:at, sel, MConst(v, selw)), MConst(vals[v+1], w), acc)
        end
        acc
    end
    function pick(sel, selw, items)                                                  # items[v + 1] when sel == v
        acc = items[1]
        for v in 1:length(items)-1; acc = w!(:mux_sel, w!(:at, sel, MConst(v, selw)), items[v+1], acc); end
        acc
    end
    minput!(m, :sen, 1); minput!(m, :sdi, 1)
    mstate!(m, :sen_q, 1); mstate!(m, :sh, CW); mstate!(m, :resp, RW)
    mstate!(m, :scan_on, 1); mstate!(m, :idx, PW); mstate!(m, :moved, 3); mstate!(m, :lost, 3)
    for p in 0:1, h in 0:n-1; mstate!(m, S(:fail, p, :_, h), 1); end
    for a in 0:n-1
        mstate!(m, S(:up, a), 1); mstate!(m, S(:srcup, a), 1); mstate!(m, S(:srct, a), PW)
        mstate!(m, S(:ipl, a), 1); mstate!(m, S(:ij, a), SB); mstate!(m, S(:opl, a), 1); mstate!(m, S(:oj, a), SB)
    end
    for p in 0:1, h in 0:n-1, r in 0:k-1; mstate!(m, S(:dm, p, :_, h, :_, r), SB); mstate!(m, S(:mx, p, :_, h, :_, r), SB); end
    # ---- command port
    mlet!(m, :n_sen, :at, :sen, zero); mlet!(m, :n_scan, :at, :scan_on, zero)
    mlet!(m, :exec, :and3, :sen_q, :n_sen, :n_scan)
    mnext!(m, :sen_q, :sen)
    mnext!(m, :sh, mlet!(m, :sh_n, :latch, :sen, MCat(MSlice(:sh, CW - 2, 0), :sdi), :sh))
    nm!(:c_op, MSlice(:sh, CW - 1, CW - 2)); nm!(:fa, MSlice(:sh, 2PW, PW + 1)); nm!(:fb, MSlice(:sh, PW, 1)); nm!(:fx, MSlice(:sh, 0, 0))
    for (v, nme) in enumerate((:is_conn, :is_rel, :is_fail, :is_rep)); mlet!(m, nme, :both, :exec, w!(:at, :c_op, MConst(v - 1, 2))); end
    mlet!(m, :va, :lt, :fa, nC); mlet!(m, :vb, :lt, :fb, nC)
    # ---- the circuit this clock works on: the command's, or the one into port idx while a failed hub is cleared
    mlet!(m, :x_dst, :mux_sel, :scan_on, :idx, :fb)
    nm!(:t_src, pick(:x_dst, PW, Any[S(:srct, a) for a in 0:n-1]))
    nm!(:up_d, pick(:x_dst, PW, Any[S(:up, a) for a in 0:n-1]))
    nm!(:pl_d, pick(:x_dst, PW, Any[S(:opl, a) for a in 0:n-1]))
    nm!(:srcup_s, pick(:fa, PW, Any[S(:srcup, a) for a in 0:n-1]))
    mlet!(m, :x_src, :mux_sel, :scan_on, :t_src, :fa)
    mlet!(m, :pref, :both, :scan_on, :pl_d)
    nm!(:delta, fit(mlet!(m, :delta_w, :sub_mod, :x_src, :x_dst, nC), PW))
    for p in 0:1
        D = cfg.planes[p+1]; d1of = zeros(Int, n); r1of = zeros(Int, n); r2of = zeros(Int, n)
        for (r1, d1) in enumerate(D), (r2, d2) in enumerate(D)
            d1 == d2 && continue
            dl = mod(d1 - d2, n); d1of[dl+1] = d1; r1of[dl+1] = r1 - 1; r2of[dl+1] = r2 - 1
        end
        nm!(S(:d1_, p), table(:delta, PW, d1of, PW)); nm!(S(:r1_, p), table(:delta, PW, r1of, SB)); nm!(S(:r2_, p), table(:delta, PW, r2of, SB))
        nm!(S(:hub_, p), fit(mlet!(m, S(:hub_w, p), :sub_mod, :x_src, S(:d1_, p), nC), PW))
        nm!(S(:f_, p), pick(S(:hub_, p), PW, Any[S(:fail, p, :_, h) for h in 0:n-1]))
    end
    mlet!(m, :fpref, :mux_sel, :pref, :f_1, :f_0); mlet!(m, :foth, :mux_sel, :pref, :f_0, :f_1)
    mlet!(m, :plane, :ne, :pref, :fpref); mlet!(m, :none, :both, :fpref, :foth)
    mlet!(m, :r1, :mux_sel, :plane, :r1_1, :r1_0); mlet!(m, :r2, :mux_sel, :plane, :r2_1, :r2_0); mlet!(m, :hub, :mux_sel, :plane, :hub_1, :hub_0)
    free = w!(:and3, inv(:up_d), inv(:srcup_s), inv(:none))
    mlet!(m, :conn_ok, :and3, :is_conn, w!(:and3, w!(:ne, :fa, :fb), :va, :vb), free)
    mlet!(m, :scan_act, :and3, :scan_on, :up_d, :fpref)
    mlet!(m, :scan_move, :both, :scan_act, inv(:foth)); mlet!(m, :scan_lose, :both, :scan_act, :foth)
    mlet!(m, :wr, :either, :conn_ok, :scan_move)
    mlet!(m, :rel_ok, :and3, :is_rel, :vb, :up_d); mlet!(m, :clr, :either, :rel_ok, :scan_lose)
    mlet!(m, :fail_go, :both, :is_fail, :va)
    # ---- registers of the ports
    for a in 0:n-1
        isd = w!(:at, :x_dst, MConst(a, PW)); iss = w!(:at, :x_src, MConst(a, PW)); ist = w!(:at, :t_src, MConst(a, PW))
        wd = w!(:both, :wr, isd); ws = w!(:both, :wr, iss)
        mnext!(m, S(:up, a), w!(:set_clr, wd, w!(:both, :clr, isd), S(:up, a)))
        mnext!(m, S(:srcup, a), w!(:set_clr, ws, w!(:both, :clr, ist), S(:srcup, a)))
        mnext!(m, S(:srct, a), w!(:latch, w!(:both, :conn_ok, isd), :fa, S(:srct, a)))
        mnext!(m, S(:ipl, a), w!(:latch, ws, :plane, S(:ipl, a))); mnext!(m, S(:ij, a), w!(:latch, ws, :r1, S(:ij, a)))
        mnext!(m, S(:opl, a), w!(:latch, wd, :plane, S(:opl, a))); mnext!(m, S(:oj, a), w!(:latch, wd, :r2, S(:oj, a)))
    end
    # ---- registers of the hubs
    for p in 0:1, h in 0:n-1
        hp = w!(:and3, :wr, w!(:at, :plane, MConst(p, 1)), w!(:at, :hub, MConst(h, PW)))
        for r in 0:k-1
            mnext!(m, S(:dm, p, :_, h, :_, r), w!(:latch, w!(:both, hp, w!(:at, :r1, MConst(r, SB))), :r2, S(:dm, p, :_, h, :_, r)))
            mnext!(m, S(:mx, p, :_, h, :_, r), w!(:latch, w!(:both, hp, w!(:at, :r2, MConst(r, SB))), :r1, S(:mx, p, :_, h, :_, r)))
        end
        here = w!(:both, w!(:at, :fx, MConst(p, 1)), w!(:at, :fa, MConst(h, PW)))
        mnext!(m, S(:fail, p, :_, h), w!(:set_clr, w!(:both, :fail_go, here), w!(:both, :is_rep, here), S(:fail, p, :_, h)))
    end
    # ---- clearing a failed hub: one output port per clock
    mlet!(m, :last, :both, :scan_on, w!(:at, :idx, MConst(n - 1, PW)))
    mnext!(m, :scan_on, w!(:set_clr, :fail_go, :last, :scan_on))
    nm!(:idx_i, fit(w!(:inc_if, :scan_on, :idx), PW)); mnext!(m, :idx, w!(:mux_sel, :fail_go, MConst(0, PW), :idx_i))
    nm!(:mv_n, fit(w!(:inc_if, :scan_move, :moved), 3)); nm!(:ls_n, fit(w!(:inc_if, :scan_lose, :lost), 3))
    mnext!(m, :moved, w!(:mux_sel, :fail_go, MConst(0, 3), :mv_n)); mnext!(m, :lost, w!(:mux_sel, :fail_go, MConst(0, 3), :ls_n))
    # ---- the answer
    nm!(:rs_shift, MCat(MSlice(:resp, RW - 2, 0), zero))
    nm!(:rs_conn, MCat(:conn_ok, :plane, :hub, :r1, :r2, zero)); nm!(:rs_rel, MCat(:rel_ok, MConst(0, RW - 1)))
    nm!(:rs_scan, MCat(w!(:at, :ls_n, MConst(0, 3)), :mv_n, :ls_n, MConst(0, RW - 7)))
    acc = w!(:latch, :sen, :rs_shift, :resp)
    acc = w!(:mux_sel, :is_conn, :rs_conn, acc); acc = w!(:mux_sel, :is_rel, :rs_rel, acc)
    acc = w!(:mux_sel, :is_rep, MConst(big(1) << (RW - 1), RW), acc); acc = w!(:mux_sel, :is_fail, MConst(0, RW), acc)
    mnext!(m, :resp, w!(:mux_sel, :last, :rs_scan, acc))
    moutput!(m, :sdo, 1, MSlice(:resp, RW - 1, RW - 1)); moutput!(m, :busy, 1, :scan_on)
    # ---- the cells. A cell is 1 when the selected leaf lies behind its upper branch.
    bits = Any[]
    for a in 0:n-1
        for (pl, j, tag) in ((S(:ipl, a), S(:ij, a), :isel), (S(:opl, a), S(:oj, a), :osel))
            sv = nm!(S(tag, a), MCat(pl, j))
            leaf(v) = (v & ((1 << SB) - 1)) < k ? k * (v >> SB) + (v & ((1 << SB) - 1)) : -1
            for up in tree_cells(sel_leaves(cfg)); push!(bits, table(sv, SB + 1, [leaf(v) in up ? 1 : 0 for v in 0:(2<<SB)-1], 1)); end
        end
    end
    for p in 0:1, h in 0:n-1, r in 0:k-1, reg in (S(:dm, p, :_, h, :_, r), S(:mx, p, :_, h, :_, r)), up in tree_cells(hub_leaves(cfg))
        push!(bits, table(reg, SB, [v in up ? 1 : 0 for v in 0:(1<<SB)-1], 1))
    end
    moutput!(m, :drv, length(bits), MCat(reverse(bits)...))
    m, (cells = length(bits), register_bits = sum(s[2].w for s in m.states), command_bits = CW, answer_bits = RW)
end

# ------------------------------------------------------------------ the reference model (per command)
mutable struct DrvModel
    cfg; conn::Dict{Int,Tuple{Int,Int}}; fail::Set{Tuple{Int,Int}}
    isel::Vector{Int}; osel::Vector{Int}; dm::Array{Int,3}; mx::Array{Int,3}
end
DrvModel(cfg) = DrvModel(cfg, Dict{Int,Tuple{Int,Int}}(), Set{Tuple{Int,Int}}(), zeros(Int, cfg.n), zeros(Int, cfg.n), zeros(Int, 2, cfg.n, cfg.k), zeros(Int, 2, cfg.n, cfg.k))
function program!(M::DrvModel, a, b, p)
    h, r1, r2 = drv_route(M.cfg, a, b, p); k = M.cfg.k
    M.isel[a+1] = k * p + r1; M.osel[b+1] = k * p + r2; M.dm[p+1, h+1, r1+1] = r2; M.mx[p+1, h+1, r2+1] = r1
    (h, r1, r2)
end
"Apply one command; returns (answer, mask of the answer bits that are defined, moved, lost)."
function apply!(M::DrvModel, op, a, b, x)
    n = M.cfg.n; full = (1 << 10) - 1
    if op == 0
        ok = a < n && b < n && a != b && !haskey(M.conn, b) && !any(v -> v[1] == a, values(M.conn))
        ok || return (0, 1 << 9, 0, 0)
        for p in 0:1
            (p, drv_route(M.cfg, a, b, p)[1]) in M.fail && continue
            h, r1, r2 = program!(M, a, b, p); M.conn[b] = (a, p)
            return ((1 << 9) | (p << 8) | (h << 5) | (r1 << 3) | (r2 << 1), full, 0, 0)
        end
        return (0, 1 << 9, 0, 0)
    elseif op == 1
        (b < n && haskey(M.conn, b)) || return (0, full, 0, 0)
        delete!(M.conn, b); return (1 << 9, full, 0, 0)
    elseif op == 2
        a < n || return (0, full, 0, 0)
        push!(M.fail, (x, a)); moved = 0; lost = 0
        for d in 0:n-1
            haskey(M.conn, d) || continue
            s, p = M.conn[d]
            (p, drv_route(M.cfg, s, d, p)[1]) in M.fail || continue
            if (1 - p, drv_route(M.cfg, s, d, 1 - p)[1]) in M.fail
                delete!(M.conn, d); lost += 1
            else
                program!(M, s, d, 1 - p); M.conn[d] = (s, 1 - p); moved += 1
            end
        end
        return (((lost == 0 ? 1 : 0) << 9) | (moved << 6) | (lost << 3), full, moved, lost)
    else
        delete!(M.fail, (x, a)); return (1 << 9, full, 0, 0)
    end
end
"The 238 cell bits the model expects."
function model_bits(M::DrvModel)
    cfg = M.cfg; b = falses(cfg.cells)
    set!(off, leaves, leaf) = for (i, up) in enumerate(tree_cells(leaves)); b[off+i] = leaf in up; end
    for a in 0:cfg.n-1; set!(off_in(cfg, a), sel_leaves(cfg), M.isel[a+1]); set!(off_out(cfg, a), sel_leaves(cfg), M.osel[a+1]); end
    for p in 0:1, h in 0:cfg.n-1, r in 0:cfg.k-1
        set!(off_dm(cfg, p, h, r), hub_leaves(cfg), M.dm[p+1, h+1, r+1]); set!(off_mx(cfg, p, h, r), hub_leaves(cfg), M.mx[p+1, h+1, r+1])
    end
    b
end

# ------------------------------------------------------------------ checks
"Commands of the check: every pair in both planes, every single hub failure under a full permutation, then random ones."
function check_commands(cfg; nrandom::Int = 1500, seed::Int = 11)
    n = cfg.n; rng = MersenneTwister(seed); cmds = NTuple{4,Int}[]
    for a in 0:n-1, b in 0:n-1
        a == b && continue
        h0 = drv_route(cfg, a, b, 0)[1]
        push!(cmds, (0, a, b, 0), (1, 0, b, 0), (2, h0, 0, 0), (0, a, b, 0), (1, 0, b, 0), (3, h0, 0, 0))
    end
    for sh in 1:n-1, p in 0:1, h in 0:n-1                       # the permutation a -> a + sh, then hub (p, h) fails
        for a in 0:n-1; push!(cmds, (0, a, mod(a + sh, n), 0)); end
        push!(cmds, (2, h, 0, p)); push!(cmds, (2, h, 0, 1 - p)); push!(cmds, (3, h, 0, 0), (3, h, 0, 1))
        for b in 0:n-1; push!(cmds, (1, 0, b, 0)); end
    end
    for _ in 1:nrandom
        u = rand(rng)
        push!(cmds, u < 0.5 ? (0, rand(rng, 0:n), rand(rng, 0:n), rand(rng, 0:1)) : u < 0.7 ? (1, rand(rng, 0:n), rand(rng, 0:n), rand(rng, 0:1)) :
                    u < 0.87 ? (2, rand(rng, 0:n), rand(rng, 0:n), rand(rng, 0:1)) : (3, rand(rng, 0:n), rand(rng, 0:n), rand(rng, 0:1)))
    end
    cmds
end

"""
Run the commands on the machine clock by clock. Checked: the cell bits equal the model after every command; the
answers equal the model; the light of every standing circuit, followed through the cell bits, arrives at its
output over a hub that has not failed; a circuit that a command does not touch keeps its path in every clock.
Returns the counts and the clock-by-clock vectors for the replay against the Verilog.
"""
function check_core(cfg, m, cmds; model_cfg = cfg)
    sim = Sim(m); M = DrvModel(model_cfg); stim = Dict{Symbol,BigInt}[]; expd = Dict{Symbol,BigInt}[]
    bad = Dict(:cells => 0, :answer => 0, :light => 0, :disturbed => 0, :busy => 0)
    st = Dict(:connect_ok => 0, :plane1 => 0, :refused => 0, :moved => 0, :lost => 0, :lost_single_failure => 0, :max_busy => 0)
    stable = Dict{Int,Tuple{Int,Int}}(); prev = nothing
    bitsof(v) = (d = v[:drv]; BitVector((d >> i) & 1 == 1 for i in 0:cfg.cells-1))
    function clock(sen, sdi)
        inp = Dict{Symbol,BigInt}(:sen => big(sen), :sdi => big(sdi)); v = sim_step!(sim, inp); push!(stim, inp); push!(expd, v)
        b = bitsof(v)
        for (d, (s, p)) in stable; t = trace(cfg, b, s); (t !== nothing && t[1] == d && t[2] == p) || (bad[:disturbed] += 1); end
        v
    end
    function send(word)                                         # returns the answer to the previous command
        ans = 0
        for i in 0:9; v = clock(1, i == 0 ? 0 : (word >> (9 - i)) & 1); ans = (ans << 1) | Int(v[:sdo]); end
        clock(0, 0); nb = 0; v = clock(0, 0)
        while v[:busy] == 1; nb += 1; nb > 20 && (bad[:busy] += 1; break); v = clock(0, 0); end
        st[:max_busy] = max(st[:max_busy], nb)
        ans, v
    end
    for (op, a, b, x) in [cmds; (3, 7, 7, 0)]                   # a last empty command reads the last answer
        before = copy(M.conn); nfail = length(M.fail)
        r = apply!(M, op, a, b, x)
        empty!(stable); for (d, sp) in before; get(M.conn, d, nothing) == sp && (stable[d] = sp); end
        ans, v = send((op << 7) | (a << 4) | (b << 1) | x)
        prev !== nothing && ((ans & prev[2]) == (prev[1] & prev[2]) || (bad[:answer] += 1))
        prev = r
        bitsof(v) == model_bits(M) || (bad[:cells] += 1)
        for (d, (s, p)) in M.conn
            t = trace(cfg, bitsof(v), s)
            (t !== nothing && t[1] == d && t[2] == p && !((t[2], t[3]) in M.fail)) || (bad[:light] += 1)
        end
        op == 0 && (r[1] >> 9 == 1 ? (st[:connect_ok] += 1; st[:plane1] += (r[1] >> 8) & 1) : (st[:refused] += 1))
        st[:moved] += r[3]; st[:lost] += r[4]; (op == 2 && nfail == 0) && (st[:lost_single_failure] += r[4])
    end
    (bad = bad, stats = st, stim = stim, expd = expd, clocks = length(stim))
end

# ------------------------------------------------------------------ the design entry of the flow
"""
    juliaxls_design(out_dir; period_ns) -> NamedTuple

The control core through MealyXLS, the checks against the model and the replay of the same clocks on the Verilog.
"""
function juliaxls_design(out_dir::AbstractString; period_ns::Real = 20.0)
    cfg = load_driver_cfg(); mkpath(out_dir); checks = String[]
    m, info = build_driver_core(cfg); cmds = check_commands(cfg); r = check_core(cfg, m, cmds)
    all(==(0), values(r.bad)) || error("ocs_driver_core differs from the model: $(r.bad)")
    s = r.stats
    push!(checks, "ocs_driver_core ($(info.cells) cell outputs, $(info.register_bits) register bits): $(length(cmds)) commands in $(r.clocks) clocks; cell bits and answers equal the model; " *
                  "the light of every standing circuit, followed through the cell bits, reaches its output over a hub that has not failed; no untouched circuit changes path in any clock")
    push!(checks, "connects accepted $(s[:connect_ok]) ($(s[:plane1]) on the protection plane), refused $(s[:refused]); circuits moved after a hub failure $(s[:moved]), lost $(s[:lost]) " *
                  "(lost when only one hub had failed: $(s[:lost_single_failure])); longest busy $(s[:max_busy]) clocks")
    wrong = (n = cfg.n, k = cfg.k, planes = [cfg.planes[1], cfg.planes[1]], cells = cfg.cells)         # control: a core built for the wrong protection plane
    rb = check_core(cfg, build_driver_core(wrong)[1], cmds[1:400])
    rb.bad[:light] > 0 || error("the check does not see a core with the wrong protection plane")
    push!(checks, "control: a core built with the working difference set in both planes fails the check ($(rb.bad[:light]) circuits not at their output in 400 commands)")
    b = build_machine(m, out_dir; reset = "rst_n"); b.ok || error("XLS build of ocs_driver_core failed: " * b.log)
    ins, outs = machine_ports(m)
    tb = write_vector_testbench(out_dir, m.name, ins, outs, r.stim, r.expd)
    ok, cyc, mis, log = run_iverilog(out_dir, [basename(tb), basename(b.verilog_path)])
    if cyc > 0 || mis >= 0
        ok || error("Verilog replay: $mis mismatches in $cyc clocks\n" * last(log, 400))
        push!(checks, "generated Verilog in Icarus Verilog: the same $cyc clocks, every output equal to the machine in every clock")
    else
        push!(checks, "Verilog replay not run (no simulator found)")
    end
    open(io -> JSON.print(io, Dict("planes" => cfg.planes, "bit_1_means" => "light to the upper branch (higher y in the layout)", "cells" => cell_map(cfg)), 1), joinpath(out_dir, "driver_cell_map.json"), "w")
    (top = m.name, verilog = [b.verilog_path], clock_port = "clk", checks = checks, info = info,
     schedule = "one machine, one step per clock; $(period_ns) ns clock")
end
