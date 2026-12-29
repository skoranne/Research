# Shared by t_billiard_quad.jl and t_billiard_device.jl: simulated chips, code of the shape alone, tables of the control chip read back from the ROM files (42 numbers per cavity, 1 nm of roughness).
using MetaFD, Random, Statistics, LinearAlgebra, SpecialFunctions, SparseArrays, TOML, SHA
for f in ("fdtd2d_te.jl", "pic2d.jl", "pic_trans.jl", "pic_thermal.jl", "billiard.jl", "billiard_wave.jl", "billiard_pic.jl", "billiard_lock.jl", "billiard_quad.jl"); addon(f); end
const QP = joinpath(@__DIR__, "..", "..", "..", "billiard_pic"); const QR = joinpath(QP, "rtl"); const QC = joinpath(@__DIR__, "..", "results", "billiard", "copies"); quad_tool(n) = Sys.which(n) !== nothing
qmat(v) = reshape(complex.(v[1:60], v[61:120]), 10, 6); qlock(i) = TOML.parsefile(joinpath(QC, "lock_$i.toml")); const QH = [qmat(qlock(i)["f0"]) for i in 0:8]; const QJ = reduce(hcat, [(q = TOML.parsefile(joinpath(QC, "shape_$i.toml")); vec(bp_align(QH[1], reshape(complex.(q["re"], q["im"]), 10, 6)) .- QH[1])) for i in 1:13])
const QHARD = (q = TOML.parsefile(joinpath(QC, "s5_12.toml")); reshape(complex.(q["re"], q["im"]), 10, 6))
const QCODE = BKCode(QH[1], 5.0 .* QJ, 5e-5); qturn(g, H) = cis.(2π .* rand(g, 10)) .* H .* transpose(cis.(2π .* rand(g, 6)))
const QPAR = Dict(m[1] => parse(Int, m[2]) for m in eachmatch(r"`define (\w+) (\d+)", read(joinpath(QR, "bk_params.vh"), String))); sx(x, b) = x >= 1 << (b - 1) ? x - 1 << b : x
qhex(f, b) = [(v = parse(Int, l; base = 16); (sx(v >> b, b), sx(v & (1 << b - 1), b))) for l in readlines(joinpath(QR, "rom", f))]
"Coordinates (in steps) from the tables in the ROM files, in floating point."
function qcoord(H); K = QPAR["BK_K"]; u = qhex("u.hex", 12); U = [reshape(first.(u), 60, K); reshape(last.(u), 60, K)]; U' * bk_vec(bk_fit(QH[1], H)) .* (QPAR["BK_CQ"] / 2.0^QPAR["BK_CS"] / norm(H) / 256); end
