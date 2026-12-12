# make_summary.jl -- tables + plots from results/{ka_*,nesl_*}.csv -> results/perf_tables.txt, results/*.png
#   julia --project=.../MetaFD scripts/make_summary.jl
using DelimitedFiles, Printf
ENV["GKSwstype"] = "100"
using Plots
const R = joinpath(@__DIR__, "..", "results")

function load(f)
    p = joinpath(R, f); isfile(p) || return Dict{String, Any}[]
    d, h = readdlm(p, ','; header = true)
    [Dict(String(h[j]) => d[i, j] for j in 1:length(h)) for i in 1:size(d, 1)]
end
ka = Dict("gpu" => load("ka_gpu.csv"), "cpu" => load("ka_cpu.csv"))
rts = ["cpp_gpu", "jl_gpu", "cpp_cpu", "cpp_gpu_nodag", "cpp_cpu_nodag"]
# rows that failed validate.jl (wrong result: vx-cpp whole-DAG fusion bug) -> printed with a trailing '!'
const BAD = Set{Tuple}()
for x in load("validation.csv")
    x["ok"] == false && push!(BAD, (x["kernel"], x["variant"], x["runtime"], x["lines"], x["len"]))
end
nesl = Dict(rt => load("nesl_$rt.csv") for rt in rts)
const LASTBAD = Ref(false)
function thr(rows, k, v, L, n)
    r = filter(x -> x["kernel"] == k && x["variant"] == v && x["lines"] == L && x["len"] == n, rows)
    LASTBAD[] = !isempty(r) && haskey(r[1], "runtime") && (k, v, r[1]["runtime"], L, n) in BAD
    isempty(r) ? NaN : (LASTBAD[] ? -1 : 1) * maximum(x -> Float64(x["Mcell_steps_per_s"]), r)
end
# negative = invalid result, printed with '!'
function f(x)
    isnan(x) && return "     - "
    b = x < 0 ? "!" : " "; x = abs(x)
    (x >= 100 ? @sprintf("%6.0f", x) : x >= 1 ? @sprintf("%6.1f", x) : @sprintf("%6.3f", x)) * b
end
rat(a, b) = isnan(a) || isnan(b) ? "    -" : @sprintf("%5.3g", abs(a) / abs(b))

io = IOBuffer()
println(io, "Throughput in M cell-steps/s (one step = forward + backward compact derivative = 2x [RHS + cyclic solve] + 2 axpy");
println(io, "for 'lin'; one full NL leapfrog step incl. CN/Newton for 'nl'; one constitutive update for 'cn').")
println(io, "KA = MetaFD KernelAbstractions kernels (deriv_x!/tri_x! etc.), Float64, same GPU/CPU (2 threads).")
println(io, "ratio = NESL / KA (thomas_x on the same device); >1 means NESL faster.\n")

println(io, "== lin: compact4 leapfrog over L periodic lines of length n ==")
hdr = ["KAg_x", "KAg_y", "KAg_rh", "cg_eo", "cg_rd", "cg_rh", "cg_seq", "cg_eoR", "cgN_eo", "cgN_rd", "c0_rd", "jg_eo",
       "KAc_x", "cc_eo", "cc_rd", "cc_rh", "ccN_rd"]
@printf(io, "%6s %8s |", "L", "n"); foreach(x -> @printf(io, "%7s", x), hdr); @printf(io, " | %6s %6s %6s\n", "rd/x", "rd/bst", "rh/rh")
cfgs = unique([(Int(x["lines"]), Int(x["len"])) for x in vcat(ka["gpu"], nesl["cpp_gpu"]) if x["kernel"] == "lin"])
t0 = load("nesl_cpp_gpu_t0.csv")
for (L, n) in sort(cfgs; by = c -> (c[2] == 256 ? 0 : 1, c[1] * c[2], c[1]))
    G = nesl["cpp_gpu"]; GN = nesl["cpp_gpu_nodag"]; C = nesl["cpp_cpu"]; CN = nesl["cpp_cpu_nodag"]
    v = [thr(ka["gpu"], "lin", "thomas_x", L, n), thr(ka["gpu"], "lin", "thomas_y", L, n), thr(ka["gpu"], "lin", "rhs_x", L, n),
         thr(G, "lin", "eo_scan", L, n), thr(G, "lin", "rd_scan", L, n), thr(G, "lin", "rhs_only", L, n),
         thr(G, "lin", "seq_thomas", L, n), thr(G, "lin", "eo_scan_ragged", L, n),
         thr(GN, "lin", "eo_scan", L, n), thr(GN, "lin", "rd_scan", L, n), thr(t0, "lin", "rd_scan", L, n),
         thr(nesl["jl_gpu"], "lin", "eo_scan", L, n),
         thr(ka["cpu"], "lin", "thomas_x", L, n), thr(C, "lin", "eo_scan", L, n), thr(C, "lin", "rd_scan", L, n),
         thr(C, "lin", "rhs_only", L, n), thr(CN, "lin", "rd_scan", L, n)]
    @printf(io, "%6d %8d |", L, n); foreach(x -> print(io, f(x)), v)
    rdv = v[5] > 0 ? v[5] : v[10]                  # valid rd-scan number (nodag if the default run was wrong)
    @printf(io, " | %6s %6s %6s\n", rat(rdv, v[1]), rat(rdv, max(abs(v[1]), abs(v[2]))), rat(v[6], v[3]))
end
println(io, "\ncolumns: KAg_* KA on GPU (x: Thomas one work-item per line, strided; y: lines along dim 2, coalesced;")
println(io, "rh: explicit RHS only); cg_* vx-cpp GPU (eo: even/odd affine scan, rd: recursive-doubling scan, rh: RHS only,")
println(io, "seq: sequential-per-line Thomas in NESL, eoR: ragged lines n/2..3n/2); cgN_* vx-cpp GPU --dag=0;")
println(io, "c0_* vx-cpp GPU --gpu-threshold=0; jg_* vx-julia GPU; KAc_x KA CPU; cc_* vx-cpp CPU, ccN_* --dag=0 (2 threads).")
println(io, "rd/x = NESL rd-scan / KA thomas_x; rd/bst = NESL rd-scan / best KA Thomas layout; rh/rh = NESL RHS / KA RHS.")
println(io, "'!' = result failed validation (vx-cpp whole-DAG fusion bug), timing shown for reference only.")
println(io, "\n== cn: pointwise CN Lorentz + Kerr Newton update, M nodes ==")
@printf(io, "%8s | %7s %7s | %7s %7s %7s | %6s %6s\n", "M", "KA_gpu", "KA_cpu", "cpp_gpu", "jl_gpu", "cpp_cpu", "cg/KAg", "cc/KAc")
for M in sort(unique([Int(x["len"]) for x in ka["gpu"] if x["kernel"] == "cn"]))
    a = thr(ka["gpu"], "cn", "newton", 1, M); b = thr(ka["cpu"], "cn", "newton", 1, M)
    c = thr(nesl["cpp_gpu"], "cn", "newton", 1, M); d = thr(nesl["jl_gpu"], "cn", "newton", 1, M)
    e = thr(nesl["cpp_cpu"], "cn", "newton", 1, M)
    @printf(io, "%8d | %s %s | %s %s %s | %s  %s\n", M, f(a), f(b), f(c), f(d), f(e), rat(c, a), rat(e, b))
end

println(io, "\n== nl: full periodic compact4 NL Maxwell step, C cells of N nodes ==")
@printf(io, "%6s %7s | %7s %7s | %7s %7s %7s %7s %7s %7s %7s | %6s %6s\n", "C", "N", "KA_gpu", "KA_cpu", "cpp_gpu", "cg_ragd",
        "cgN", "cg_t0", "jl_gpu", "cpp_cpu", "ccN", "cg/KAg", "cc/KAc")
for (C, N) in sort(unique([(Int(x["lines"]), Int(x["len"])) for x in ka["gpu"] if x["kernel"] == "nl"]); by = c -> (c[2] == 256 ? 0 : 1, c[1] * c[2]))
    a = thr(ka["gpu"], "nl", "thomas_x", C, N); b = thr(ka["cpu"], "nl", "thomas_x", C, N)
    c = thr(nesl["cpp_gpu"], "nl", "eo_scan", C, N); cr = thr(nesl["cpp_gpu"], "nl", "eo_scan_ragged", C, N)
    d = thr(nesl["jl_gpu"], "nl", "eo_scan", C, N); e = thr(nesl["cpp_cpu"], "nl", "eo_scan", C, N)
    gn = thr(nesl["cpp_gpu_nodag"], "nl", "eo_scan", C, N); g0 = thr(load("nesl_cpp_gpu_t0.csv"), "nl", "eo_scan", C, N)
    en = thr(nesl["cpp_cpu_nodag"], "nl", "eo_scan", C, N)
    cv = c > 0 ? c : gn; ev = e > 0 ? e : en
    @printf(io, "%6d %7d | %s %s | %s %s %s %s %s %s %s | %s  %s\n", C, N, f(a), f(b), f(c), f(cr), f(gn), f(g0), f(d), f(e), f(en),
            rat(cv, a), rat(ev, b))
end
s = String(take!(io)); print(s)
write(joinpath(R, "perf_tables.txt"), s)

# ---------------------------------------------------------------- plots
function series(rows, k, v; n = 256)
    r = sort(filter(x -> x["kernel"] == k && x["variant"] == v && x["len"] == n, rows); by = x -> x["cells"])
    Float64[x["cells"] for x in r], Float64[x["Mcell_steps_per_s"] for x in r]
end
p = plot(; xscale = :log10, yscale = :log10, xlabel = "cells (L lines x 256)", ylabel = "M cell-steps / s",
         title = "compact4 leapfrog over lines (GB10)", legend = :bottomright, size = (800, 520))
for (rows, v, lab) in ((ka["gpu"], "thomas_x", "KA GPU Thomas (x, strided)"), (ka["gpu"], "thomas_y", "KA GPU Thomas (y, coalesced)"),
                       (ka["gpu"], "rhs_x", "KA GPU RHS only"), (nesl["cpp_gpu"], "eo_scan", "NESL vx-cpp GPU eo-scan"),
                       (nesl["cpp_gpu"], "rd_scan", "NESL vx-cpp GPU rd-scan"), (nesl["cpp_gpu"], "rhs_only", "NESL vx-cpp GPU RHS only"),
                       (nesl["jl_gpu"], "eo_scan", "NESL vx-julia GPU eo-scan"), (nesl["cpp_cpu"], "eo_scan", "NESL vx-cpp CPU eo-scan"),
                       (ka["cpu"], "thomas_x", "KA CPU Thomas"))
    x, y = series(rows, "lin", v); isempty(x) || plot!(p, x, y; marker = :o, label = lab)
end
savefig(p, joinpath(R, "lin_throughput.png"))
p = plot(; xscale = :log10, yscale = :log10, xlabel = "cells (C cells x 256)", ylabel = "M cell-steps / s",
         title = "full NL Maxwell step, batched cells (GB10)", legend = :bottomright, size = (800, 520))
for (rows, v, lab) in ((ka["gpu"], "thomas_x", "KA GPU"), (ka["cpu"], "thomas_x", "KA CPU"),
                       (nesl["cpp_gpu"], "eo_scan", "NESL vx-cpp GPU"), (nesl["jl_gpu"], "eo_scan", "NESL vx-julia GPU"),
                       (nesl["cpp_cpu"], "eo_scan", "NESL vx-cpp CPU"))
    x, y = series(rows, "nl", v); isempty(x) || plot!(p, x, y; marker = :o, label = lab)
end
savefig(p, joinpath(R, "nl_throughput.png"))
