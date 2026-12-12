# bench_nesl.jl -- run the NESL benchmark VCODE (vc/bench_{lin,cn,nl}) on a VCODE runtime and
# append to results/nesl_<rt>.csv.  Timings are NESL time() of the timed region (after a 1-step
# warm-up in the same process, so vx-julia's per-kernel JIT and vx-cpp's fused-kernel JIT are
# excluded), sizes from configs.jl.
#   julia --project=.../MetaFD scripts/bench_nesl.jl RT [lin|cn|nl ...] [only=substr]
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "configs.jl"))

rt = Symbol(ARGS[1])
onlyarg = filter(a -> startswith(a, "only="), ARGS)
only = isempty(onlyarg) ? nothing : eval(Meta.parse(split(onlyarg[1], "=", limit = 2)[2]))   # e.g. only=[(65536,16)]
keep(c) = only === nothing || c in only
kinds = length(ARGS) > 1 ? filter(a -> !startswith(a, "only="), ARGS[2:end]) : ["lin", "cn", "nl"]
isempty(kinds) && (kinds = ["lin", "cn", "nl"])
const MODES = Dict(0 => "eo_scan", 1 => "rd_scan", 2 => "rhs_only")
modes_for(rt) = rt in (:jl_gpu, :jl_cpu) ? (0, 2) : (0, 1, 2)
# per-runtime copies of the VCODE and its input files, so runs on different runtimes can overlap
const DATR = mkpath(joinpath(DATA, string(rt)))
function vc(name)
    src = joinpath(VCDIR, name, "prog_00001.vc"); dst = joinpath(VCDIR, name, "prog_00001_$(rt).vc")
    write(dst, replace(read(src, String), joinpath(DATA, name * "_") => joinpath(DATR, name * "_")))
    dst
end
const NREP = parse(Int, get(ENV, "NESL_NREP", "2"))
"run NREP times, keep the run with the smallest timed region (index ti); the first run fills the JIT caches"
function best(name, ti)
    best = nothing
    for _ in 1:NREP
        v = lastvec(run_vc(rt, vc(name)))
        (best === nothing || v[ti] < best[ti]) && (best = v)
    end
    best
end
out = joinpath(NB, "results", "nesl_$(rt).csv")
newfile = !isfile(out)
io = open(out, "a")
newfile && println(io, "kernel,variant,runtime,lines,len,reps,cells,t_setup,t_warm,t_run,Mcell_steps_per_s,chk1,chk2")
function rec(k, v, L, n, R, cells, ts, tw, tr, c1, c2)
    r = @sprintf("%s,%s,%s,%d,%d,%d,%d,%.6g,%.6g,%.6g,%.6g,%.17g,%.17g", k, v, rt, L, n, R, cells, ts, tw, tr,
                 cells * R / tr / 1e6, c1, c2)
    println(r); println(io, r); flush(io)
end
h = 0.02; dt = 0.9 / stability_rho(STAGGERED[:compact4]) * h
S = STAGGERED[:compact4]

if "lin" in kinds
    for (L, n) in LIN_CONFIGS, mode in modes_for(rt), var in (0, 1)
        keep((L, n)) || continue
        var == 1 && !(n == 256 && L >= 256) && continue               # ragged lines: only a few sizes
        R = lin_reps(L, n, rt)
        mode == 2 && (R *= 4)
        wvec(joinpath(DATR, "bench_lin_i.txt"), [L, n, R, mode, var])
        wvec(joinpath(DATR, "bench_lin_f.txt"), [h, S.α, S.a, S.b, 0.005])
        v = try best("bench_lin", 3) catch e; @warn "lin $L $n $mode failed" e; continue end
        rec("lin", MODES[mode] * (var == 1 ? "_ragged" : ""), L, n, R, Int(v[4]), v[1], v[2], v[3], v[5], v[6])
    end
end
if "seq" in kinds
    for (L, n) in ((16, 256), (256, 256), (1024, 256), (256, 64), (256, 1024))
        R = max(2, lin_reps(L, n, rt) ÷ 16)
        wvec(joinpath(DATR, "bench_seq_i.txt"), [L, n, R, 0, 0])
        wvec(joinpath(DATR, "bench_seq_f.txt"), [h, S.α, S.a, S.b, 0.005])
        v = try best("bench_seq", 3) catch e; @warn "seq $L $n failed" e; continue end
        rec("lin", "seq_thomas", L, n, R, Int(v[4]), v[1], v[2], v[3], v[5], v[6])
    end
end
if "cn" in kinds
    for M in CN_SIZES
        keep((1, M)) || continue
        R = cn_reps(M, rt)
        wvec(joinpath(DATR, "bench_cn_i.txt"), [M, R]); wvec(joinpath(DATR, "bench_cn_f.txt"), mat_params(dt))
        v = try best("bench_cn", 2) catch e; @warn "cn $M failed" e; continue end
        rec("cn", "newton", 1, M, R, M, 0.0, v[1], v[2], v[4], v[5])
    end
end
if "nl" in kinds
    for (C, N) in NL_CONFIGS, var in (0, 1)
        keep((C, N)) || continue
        var == 1 && !(N == 256 && C >= 64) && continue
        R = nl_reps(C, N, rt)
        wvec(joinpath(DATR, "bench_nl_i.txt"), [C, N, R, var])
        wvec(joinpath(DATR, "bench_nl_f.txt"), vcat(mat_params(dt), scheme_params(h, :compact4)))
        v = try best("bench_nl", 3) catch e; @warn "nl $C $N failed" e; continue end
        rec("nl", "eo_scan" * (var == 1 ? "_ragged" : ""), C, N, R, Int(v[4]), v[1], v[2], v[3], v[5], v[6])
    end
end
close(io)
