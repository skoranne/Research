# make_summary_opt2.jl -- second-round tables (bench_nesl_opt2.jl rows) -> results/perf_tables_opt2.txt
#   julia --project=.../MetaFD scripts/make_summary_opt2.jl [TAG_NEW] [TAG_OLD]
# Reads results/ka_gpu.csv (KA Thomas, original study), results/opt2_ka_gpu.csv (KA, same Green-stencil
# algorithm), results/nesl_cpp_gpu*.csv (original NESL rows, as published), results/opt2_nesl_<TAG>.csv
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
for f in ("validation.csv", "validation_opt2.csv"), x in load(f)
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

ka = load("ka_gpu.csv"); kag = load("opt2_ka_gpu.csv"); kag1 = load("opt_ka_gpu.csv")
NEW = load("opt2_nesl_$(TAGN).csv"); OLD = load("opt2_nesl_$(TAGO).csv"); OPT1 = load("opt_nesl_cpp_gpu.csv")
G = load("nesl_cpp_gpu.csv"); GN = load("nesl_cpp_gpu_nodag.csv")

io = IOBuffer()
println(io, "Second optimisation round (vx-cpp 779d34b: loop-JIT trace cache, emit-memo fix), vx-cpp GPU (GB10), Float64.")
println(io, "Throughput in M cell-steps/s (perf_tables.txt definitions). ratio = NESL / KA (>1: NESL faster). '!' = failed validation.")
println(io, "opt1 = round-1 rows (results/opt_nesl_cpp_gpu.csv, perf_tables_opt.txt); opt2 = this round, re-measured on the same")
println(io, "binary for every variant; old = original kernels re-measured now (eo-scan / rd-scan / packing Newton), every size.")
println(io, "KA = MetaFD Thomas kernels (original study); KAgr = KA running the same Green stencil, re-measured now.")
println(io, "The GPU was shared with other tenants' jobs (90+% utilisation at times): compare columns measured in this round.\n")

println(io, "== lin: compact4 leapfrog over L periodic lines of length n ==")
@printf(io, "%6s %8s | %7s %7s | %7s %7s %7s | %6s %6s %6s\n", "L", "n", "KA", "KAgr", "old", "opt1", "opt2", "o2/KA", "o2/gr", "o2/old")
for (L, n) in sort(unique([(Int(x["lines"]), Int(x["len"])) for x in NEW if x["kernel"] == "lin"]); by = c -> (c[2] == 256 ? 0 : 1, c[1] * c[2]))
    kb = best(thr(ka, "lin", "thomas_x", L, n), thr(ka, "lin", "thomas_y", L, n)); kg = thr(kag, "lin", "green_x", L, n)
    o = thr(OLD, "lin", "rd_scan", L, n); a1 = thr(OPT1, "lin", "green_red", L, n); a2 = thr(NEW, "lin", "green_red", L, n)
    @printf(io, "%6d %8d | %s %s | %s %s %s | %s %s %s\n", L, n, f(kb), f(kg), f(o), f(a1), f(a2), rat(a2, kb), rat(a2, kg), rat(a2, o))
end

println(io, "\n== cn: pointwise CN Lorentz + Kerr Newton update, M nodes ==")
@printf(io, "%8s | %7s | %7s | %7s | %7s %7s | %6s %6s\n", "M", "KA", "old", "opt1", "hybrid", "loopjit", "lj/KA", "lj/hyb")
for M in sort(unique([Int(x["len"]) for x in NEW if x["kernel"] == "cn"]))
    k = thr(ka, "cn", "newton", 1, M); o = thr(OLD, "cn", "newton", 1, M)
    a1 = bestv(thr(OPT1, "cn", "newton_hybrid", 1, M), thr(OPT1, "cn", "newton_packed_nc", 1, M))
    h = thr(NEW, "cn", "newton_hybrid", 1, M); u = thr(NEW, "cn", "newton_loopjit", 1, M)
    @printf(io, "%8d | %s | %s | %s | %s %s | %s %s\n", M, f(k), f(o), f(a1), f(h), f(u), rat(u, k), rat(u, h))
end

println(io, "\n== nl: full periodic compact4 NL Maxwell step, C cells of N nodes ==")
@printf(io, "%6s %7s | %7s %7s | %7s %7s | %7s %7s | %6s %6s %6s\n", "C", "N", "KA", "KAgr", "old", "opt1", "red_h", "red_lj", "o2/KA", "o2/gr", "o2/old")
for (C, N) in sort(unique([(Int(x["lines"]), Int(x["len"])) for x in NEW if x["kernel"] == "nl"]); by = c -> (c[2] == 256 ? 0 : 1, c[1] * c[2]))
    k = thr(ka, "nl", "thomas_x", C, N); kg = thr(kag, "nl", "green_x", C, N)
    o = thr(OLD, "nl", "eo_scan", C, N); a1 = thr(OPT1, "nl", "green_red", C, N)
    rh = thr(NEW, "nl", "green_red", C, N); rl = thr(NEW, "nl", "green_red_loopnewton", C, N); b = bestv(rh, rl)
    @printf(io, "%6d %7d | %s %s | %s %s | %s %s | %s %s %s\n", C, N, f(k), f(kg), f(o), f(a1), f(rh), f(rl), rat(b, k), rat(b, kg), rat(b, o))
end
println(io, "red_h = cfd.nesl k + hybrid Newton (h); red_lj = k + loop-JIT Newton (m, cfd.nesl r: nl_step_v); o2 = best valid of the two.")
s = String(take!(io)); print(s)
write(joinpath(R, "perf_tables_opt2.txt"), s)
