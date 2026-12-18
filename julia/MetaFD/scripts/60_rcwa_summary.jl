# Builds results/rcwa/summary.txt from
#   results/rcwa/match.txt, conv.csv, timing_ours.csv, backends.txt and euv_bench/timing/fmmax_*.csv
#   julia --project=. scripts/60_rcwa_summary.jl
using Printf, DelimitedFiles
const OUT = joinpath(@__DIR__, "..", "results", "rcwa")
const TIM = joinpath(@__DIR__, "..", "euv_bench", "timing")

function readcsv(p)
    isfile(p) || return Dict{String,Vector{String}}[]
    L = filter(l -> !startswith(l, "#") && !isempty(strip(l)), readlines(p))
    h = split(L[1], ",")
    [Dict(String(h[k]) => String(v[k]) for k in eachindex(h)) for v in split.(L[2:end], ",") if length(v) == length(h)]
end

conv = readcsv(joinpath(OUT, "conv.csv"))
ours_t = readcsv(joinpath(OUT, "timing_ours.csv"))
fm_t = reduce(vcat, [readcsv(joinpath(TIM, f)) for f in readdir(TIM) if startswith(f, "fmmax_") && endswith(f, ".csv")]; init = Dict{String,String}[])

io = open(joinpath(OUT, "summary.txt"), "w")
say(a...) = (s = string(a...); println(s); println(io, s))
say("RCWA (MetaFD src/rcwa.jl) vs FMMAX 0.11.0 on EUV mask benchmark euv_bench/spec.json")
say("="^100)
if isfile(joinpath(OUT, "match.txt"))
    m = readlines(joinpath(OUT, "match.txt"))
    say("\n1. Identical discrete problem (same orders, pixel grid, formulation): ", last(m))
    np = count(l -> occursin("PASS", l), m); nf = count(l -> occursin("FAIL", l), m)
    say("   $np comparisons PASS (<= 1e-9 relative), $nf FAIL   (details: results/rcwa/match.txt)")
end

# accuracy vs converged, per case and number of terms
say("\n2. Accuracy and speed.  err = max |r - r_conv| over propagating orders, s/p, incidences (unit incident E)")
say("   FMMAX err: best of FFT / POL / JONES_DIRECT at that truncation; ours: Li factorization, exact coefficients")
say("   times: warm wall time for the whole incidence set (both polarizations), GB10 host spark-bc08")
say(@sprintf("%-9s %-6s %5s %-9s %3s | %-10s %-10s | %10s %10s %8s  %s", "case", "trunc", "N", "incset", "nb",
             "FMMAX err", "ours err", "FMMAX s", "ours s", "speedup", "ours method / FMMAX config"))
keys_t = unique([(r["case"], r["trunc"], r["incset"]) for r in ours_t])
for (case, tr, inc) in keys_t
    rows = filter(r -> r["case"] == case && r["trunc"] == tr && r["incset"] == inc, ours_t)
    best = rows[argmin([parse(Float64, r["warm_s"]) for r in rows])]
    fr = filter(r -> r["case"] == case && r["trunc"] == tr && r["incset"] == inc && occursin("cuda", r["device"]), fm_t)
    fbest = isempty(fr) ? nothing : fr[argmin([parse(Float64, r["warm_s_median"]) for r in fr])]
    ce = filter(r -> r["case"] == case && r["trunc"] == tr, conv)
    fe = [parse(Float64, r["err_vs_converged"]) for r in ce if r["solver"] == "fmmax"]
    oe = [parse(Float64, r["err_vs_converged"]) for r in ce if r["solver"] == "ours" && r["form"] == "li_analytic"]
    tf = fbest === nothing ? NaN : parse(Float64, fbest["warm_s_median"]); to = parse(Float64, best["warm_s"])
    say(@sprintf("%-9s %-6s %5s %-9s %3s | %-10s %-10s | %10.3f %10.3f %8.1f  %s / %s", case, tr, best["num_terms"], inc, best["nb"],
                 isempty(fe) ? "-" : @sprintf("%.2e", minimum(fe)), isempty(oe) ? "-" : @sprintf("%.2e", minimum(oe)),
                 tf, to, tf / to, best["method"], fbest === nothing ? "-" : fbest["form"] * "/" * fbest["stack"]))
end

say("\n3. Convergence tables (error vs converged reference): results/rcwa/conv.txt")
isfile(joinpath(OUT, "conv.txt")) && foreach(l -> say("   ", l), readlines(joinpath(OUT, "conv.txt")))
say("\n4. Back-end kernels: results/rcwa/backends.txt")
isfile(joinpath(OUT, "backends.txt")) && foreach(l -> say("   ", l), readlines(joinpath(OUT, "backends.txt")))
say("\n5. All timings: results/rcwa/timing_ours.csv, euv_bench/timing/fmmax_<host>_<platform>.csv")
close(io)
