# make_summary_opt.jl -- before/after tables for the constant-depth NESL kernels -> results/perf_tables_opt.txt
#   julia --project=.../MetaFD scripts/make_summary_opt.jl [TAG_NEW] [TAG_OLD]
# Reads results/ka_gpu.csv (KA Thomas, original study), results/opt_ka_gpu.csv (KA, same Green-stencil
# algorithm), results/nesl_cpp_gpu*.csv (original NESL rows, as published), results/opt_nesl_<TAG>.csv
# (bench_nesl_opt.jl: new kernels, and the original kernels re-measured with the fixed runtime), and the
# validation files; a row that failed validation is printed with '!'.
using DelimitedFiles, Printf
const R = joinpath(@__DIR__, "..", "results")
const TAGN = get(ARGS, 1, "cpp_gpu"); const TAGO = get(ARGS, 2, "cpp_gpu_oldk")
function load(f)
    p = joinpath(R, f); isfile(p) || return Dict{String, Any}[]
    d, h = readdlm(p, ','; header = true)
    [Dict(String(h[j]) => d[i, j] for j in 1:length(h)) for i in 1:size(d, 1)]
end
const BAD = Set{Tuple}()
for f in ("validation.csv", "validation_opt.csv"), x in load(f)
    x["ok"] == false && push!(BAD, (x["kernel"], x["variant"], string(x["runtime"]), x["lines"], x["len"]))
end
function thr(rows, k, v, L, n)
    r = filter(x -> x["kernel"] == k && x["variant"] == v && x["lines"] == L && x["len"] == n, rows)
    isempty(r) && return NaN
    bad = haskey(r[1], "runtime") && (k, v, string(r[1]["runtime"]), L, n) in BAD
    (bad ? -1 : 1) * maximum(x -> Float64(x["Mcell_steps_per_s"]), r)
end
f(x) = isnan(x) ? "     - " : ((y = abs(x)) >= 100 ? @sprintf("%6.0f", y) : y >= 1 ? @sprintf("%6.1f", y) : @sprintf("%6.3f", y)) * (x < 0 ? "!" : " ")
rat(a, b) = isnan(a) || isnan(b) || a < 0 ? "     -" : @sprintf("%6.3g", abs(a) / abs(b))
okv(a, b) = isnan(a) || a < 0 ? b : a                       # first valid of two numbers
bestv(xs...) = (v = filter(x -> !isnan(x) && x > 0, collect(xs)); isempty(v) ? NaN : maximum(v))   # best valid
best(xs...) = maximum(x -> isnan(x) ? -Inf : abs(x), xs)

ka = load("ka_gpu.csv"); kag = load("opt_ka_gpu.csv")
G = load("nesl_cpp_gpu.csv"); GN = load("nesl_cpp_gpu_nodag.csv")
NEW = load("opt_nesl_$(TAGN).csv"); OLD = load("opt_nesl_$(TAGO).csv")

io = IOBuffer()
println(io, "Constant-depth NESL kernels vs the original NESL kernels and KA, vx-cpp GPU (GB10), Float64.")
println(io, "Throughput in M cell-steps/s, same definitions as perf_tables.txt.  ratio = NESL / KA (>1: NESL faster).")
println(io, "old = original kernels (lin: rd-scan, nl: eo-scan, cn: packing Newton); pub = as published in perf_tables.txt")
println(io, "(--dag=0 value where the default run failed validation); fix = re-measured with the fixed vx-cpp (timer flush).")
println(io, "new = cfd.nesl f/g/h/k: one (2K+4)-point Green-function stencil per derivative; Newton: hybrid (h) or unchecked packing (l).")
println(io, "KA = MetaFD Thomas kernels (x: one work-item per line; y: coalesced); KAgr = KA with the same Green stencil.\n")

println(io, "== lin: compact4 leapfrog over L periodic lines of length n ==")
@printf(io, "%6s %8s | %7s %7s %7s | %7s %7s | %7s %7s %7s %7s | %6s %6s %6s %6s\n", "L", "n", "KA_x", "KA_y", "KAgr",
        "old_pub", "old_fix", "red", "flat", "nested", "r_ragd", "old/KA", "new/KA", "new/gr", "speedup")
for (L, n) in sort(unique([(Int(x["lines"]), Int(x["len"])) for x in NEW if x["kernel"] == "lin"]); by = c -> (c[2] == 256 ? 0 : 1, c[1] * c[2]))
    kx = thr(ka, "lin", "thomas_x", L, n); ky = thr(ka, "lin", "thomas_y", L, n); kg = thr(kag, "lin", "green_x", L, n)
    op = okv(thr(G, "lin", "rd_scan", L, n), thr(GN, "lin", "rd_scan", L, n)); of = thr(OLD, "lin", "rd_scan", L, n)
    nf = thr(NEW, "lin", "green_flat", L, n); nn = thr(NEW, "lin", "green_nested", L, n); nr = thr(NEW, "lin", "green_red_ragged", L, n)
    n6 = thr(NEW, "lin", "green_flat6", L, n); nd = thr(NEW, "lin", "green_red", L, n)
    kb = best(kx, ky); nb = bestv(nd, nf, n6, nn); ob = okv(of, op)
    @printf(io, "%6d %8d | %s %s %s | %s %s | %s %s %s %s | %s %s %s %s\n", L, n, f(kx), f(ky), f(kg), f(op), f(of), f(nd), f(nf), f(nn), f(nr),
            rat(ob, kb), rat(nb, kb), rat(nb, kg), rat(nb, ob))
end
println(io, "red = cfd.nesl k (all terms in one segmented sum), flat = g, nested = f; new = best valid of these and j.  old/KA, new/KA: vs the best KA Thomas layout; new/gr: vs KA running the same stencil; speedup = new / old (fix, else pub).")

println(io, "\n== cn: pointwise CN Lorentz + Kerr Newton update, M nodes ==")
@printf(io, "%8s | %7s | %7s %7s | %7s %7s | %6s %6s %6s\n", "M", "KA", "old_pub", "old_fix", "hybrid", "pack_nc", "old/KA", "new/KA", "speedup")
for M in sort(unique([Int(x["len"]) for x in NEW if x["kernel"] == "cn"]))
    k = thr(ka, "cn", "newton", 1, M); op = thr(G, "cn", "newton", 1, M); of = thr(OLD, "cn", "newton", 1, M)
    nm = thr(NEW, "cn", "newton_masked", 1, M); nh = thr(NEW, "cn", "newton_hybrid", 1, M); np = thr(NEW, "cn", "newton_packed_nc", 1, M)
    ob = okv(of, op); nb = bestv(nm, nh, np)
    @printf(io, "%8d | %s | %s %s | %s %s | %s %s %s\n", M, f(k), f(op), f(of), f(nh), f(np), rat(ob, k), rat(nb, k), rat(nb, ob))
end

println(io, "\n== nl: full periodic compact4 NL Maxwell step, C cells of N nodes ==")
@printf(io, "%6s %7s | %7s %7s | %7s %7s | %7s %7s %7s %7s | %6s %6s %6s %6s\n", "C", "N", "KA", "KAgr", "old_pub", "old_fix",
        "red", "flat", "nested", "r_ragd", "old/KA", "new/KA", "new/gr", "speedup")
for (C, N) in sort(unique([(Int(x["lines"]), Int(x["len"])) for x in NEW if x["kernel"] == "nl"]); by = c -> (c[2] == 256 ? 0 : 1, c[1] * c[2]))
    k = thr(ka, "nl", "thomas_x", C, N); kg = thr(kag, "nl", "green_x", C, N)
    op = okv(thr(G, "nl", "eo_scan", C, N), thr(GN, "nl", "eo_scan", C, N)); of = thr(OLD, "nl", "eo_scan", C, N)
    nf = thr(NEW, "nl", "green_flat", C, N); nn = thr(NEW, "nl", "green_nested", C, N); nr = thr(NEW, "nl", "green_red_ragged", C, N)
    n6 = thr(NEW, "nl", "green_flat6", C, N); nd = thr(NEW, "nl", "green_red", C, N)
    ob = okv(of, op); nb = bestv(nd, nf, n6, nn)
    @printf(io, "%6d %7d | %s %s | %s %s | %s %s %s %s | %s %s %s %s\n", C, N, f(k), f(kg), f(op), f(of), f(nd), f(nf), f(nn), f(nr),
            rat(ob, k), rat(nb, k), rat(nb, kg), rat(nb, ob))
end
println(io, "hybrid = cfd.nesl h (6 masked rounds, then packed tail); pack_nc = cfd.nesl l (original packing recursion, unchecked).")
s = String(take!(io)); print(s)
write(joinpath(R, "perf_tables_opt.txt"), s)
