# Model of the control chip and of the key engine at the level of the SPI frames, for tests of the C driver, of the registers in rtl/ and for programs without hardware. Include
# billiard_lock.jl first. The cavity is a simulated chip: `field(f)` is its transfer matrix (readings x feeds) with the laser `f` GHz beside the setting used at enrolment.
using SHA, Random
include(joinpath(@__DIR__, "gen_regs.jl"))
mutable struct BKChip
    regs; val::Dict{Tuple{String, String}, UInt32}; fin::Vector{UInt8}; fout::Vector{UInt8}; key::Union{Nothing, Vector{UInt8}}
    field; code::BKCode; miss::Float64; noise::Float64; rng; weak::Bool                        # miss: error of the coarse lock in GHz; noise: relative power; weak: failing random source
end
function BKChip(field, code; miss = 0.0, noise = 0.0, rng = Random.default_rng()); R = check(regs()); BKChip(R, Dict((r["name"], f["name"]) => UInt32(f["reset"]) for r in R for f in r["fields"]), UInt8[], UInt8[], nothing, field, code, miss, noise, rng, false); end
bk_get(c, r, f) = c.val[(r, f)]
bk_set!(c, r, f, v) = (c.val[(r, f)] = UInt32(v))
bk_fail!(c, e) = (bk_set!(c, "ERR", e, 1); bk_set!(c, "IRQ", "ERR", 1))
function bk_peek(c, r)
    r["name"] == "FIFO" && return reinterpret(UInt32, [c.fout; zeros(UInt8, 4)][1:4])[1]; bk_set!(c, "STATUS", "READY", 1); bk_set!(c, "STATUS", "KEY_VALID", c.key !== nothing); bk_set!(c, "FIFO_STAT", "IN", length(c.fin)); bk_set!(c, "FIFO_STAT", "OUT", length(c.fout))
    v = UInt32(0); for f in r["fields"]; f["access"] == "wo" || (v |= bk_get(c, r["name"], f["name"]) << f["bits"][2]); end; v
end
function bk_word!(c, a, w::UInt32)
    i = findfirst(r -> r["addr"] == a, c.regs); i === nothing && return; r = c.regs[i]; n = r["name"]; frozen = bk_get(c, "LOCKDOWN", "CFG") == 1
    for f in r["fields"]; x = UInt32((w & mask(f)) >> f["bits"][2]); k = f["access"]; o = bk_get(c, n, f["name"])
        k == "rw" || (k == "rwl" && !frozen) ? bk_set!(c, n, f["name"], x) : k == "w1s" ? bk_set!(c, n, f["name"], o | x) : k == "w1c" ? bk_set!(c, n, f["name"], o & ~x) : k == "fifo" ? (length(c.fin) <= 508 && append!(c.fin, reinterpret(UInt8, [w]))) : k == "wo" ? bk_command!(c, Int(x)) : nothing; end
end
bk_reading(c, f) = (H = c.field(f + c.miss); H .+ sqrt(c.noise / 2 / length(H)) * norm(H) .* complex.(randn(c.rng, size(H)), randn(c.rng, size(H))))
bk_hash(n) = sha256([codeunits("billiard key 1"); reinterpret(UInt8, Int16.(n))])
function bk_command!(c, op)
    empty!(c.fout); inp = copy(c.fin); empty!(c.fin); n = Int(bk_get(c, "LEN", "N")); nd = length(c.code.s)
    if op == 1
        bk_get(c, "LOCKDOWN", "ENROLL") == 1 && return bk_fail!(c, "DENIED"); e = bk_enrol(c.code, bk_reading(c, -c.miss)); w = clamp.(round.(Int, 256 .* e.w), -128, 127); c.key = bk_hash(e.n); pub = [UInt8.(codeunits("BKH1")); reinterpret(UInt8, [UInt16(nd)]); 0x00; 0x00; reinterpret(UInt8, Int8.(w)); zeros(UInt8, mod(-nd, 4))]
        append!(c.fout, pub, hmac_sha256(c.key, [codeunits("check"); pub]))
    elseif op == 2
        c.key = nothing; (length(inp) == 40 + nd + mod(-nd, 4) && inp[1:4] == codeunits("BKH1")) || return bk_fail!(c, "KEYCHECK"); pub = inp[1:end-32]; w = reinterpret(Int8, inp[9:8+nd]) ./ 256; h = Int(bk_get(c, "SCAN", "HALF")); st = 0.1bk_get(c, "SCAN", "STEP")
        q = [bk_read(c.code, w, bk_reading(c, (k - h) * st)) for k in 0:2h]; m = [min(65535, round(Int, 65536x.misfit)) for x in q]; k = argmin(m); bk_set!(c, "SCAN_MON", "BEST", k - 1); bk_set!(c, "SCAN_MON", "MISFIT", m[k]); m[k] > bk_get(c, "SCAN", "MAX") && return bk_fail!(c, "MISFIT")
        s = bk_hash(q[k].n); hmac_sha256(s, [codeunits("check"); pub]) == inp[end-31:end] || return bk_fail!(c, "KEYCHECK"); c.key = s
    elseif op in (3, 4)
        c.key === nothing && return bk_fail!(c, "NOKEY"); append!(c.fout, hmac_sha256(c.key, [codeunits(op == 3 ? "derive" : "auth"); inp[1:min(n, length(inp))]]))
    elseif op == 5; c.weak && return bk_fail!(c, "HEALTH"); append!(c.fout, rand(c.rng, UInt8, n), zeros(UInt8, mod(-n, 4)))
    elseif op == 7; c.weak && return bk_fail!(c, "HEALTH")
    elseif op == 15; c.key = nothing; return
    elseif op != 6; return bk_fail!(c, "OPCODE"); end
    bk_set!(c, "IRQ", "DONE", 1)
end
"One SPI frame: bytes in, bytes out."
function bk_frame!(c, tx)
    rx = zeros(UInt8, length(tx)); a = Int(tx[1] & 0x7f)
    if tx[1] & 0x80 != 0; for k in 2:4:length(tx)-3; bk_word!(c, a, ntoh(reinterpret(UInt32, tx[k:k+3])[1])); end
    else; i = findfirst(r -> r["addr"] == a, c.regs); for k in 3:4:length(tx)-3; v = i === nothing ? UInt32(0) : bk_peek(c, c.regs[i]); rx[k:k+3] = reinterpret(UInt8, [hton(v)]); a == 0x15 && deleteat!(c.fout, 1:min(4, length(c.fout))); end; end; rx
end
