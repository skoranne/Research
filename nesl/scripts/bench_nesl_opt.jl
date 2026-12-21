# bench_nesl_opt.jl -- benchmark the constant-depth NESL kernels (cfd.nesl sections f, g) on a VCODE
# runtime; same sizes (configs.jl), inputs and NESL time() regions as bench_nesl.jl.
#   julia --project=.../MetaFD scripts/bench_nesl_opt.jl RT [lin|cn|nl|lin_old|cn_old|nl_old ...] [only=[(L,n),...]] [tag=NAME]
# Drivers: vc/bench_lin_t (nested Green stencil), vc/bench_lin_f (flat), vc/bench_lin_f6 (flat, 6 terms/round),
#          vc/bench_cn_t (masked Newton, any() per round), vc/bench_cn_h (hybrid Newton), vc/bench_cn_p (packing Newton, unchecked), vc/bench_nl_t / bench_nl_f (full NL step, nested / flat).
# Extra vx-cpp flags: env NESL_VX_EXTRA="--flag1 --flag2"; the row's runtime column is RT or tag.
# Appends to results/opt_nesl_<rt or tag>.csv (prefix opt_ so validate.jl / make_summary.jl of the
# original study do not pick these rows up).
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "configs.jl"))

rt = Symbol(ARGS[1])
opt(k) = (a = filter(x -> startswith(x, k * "="), ARGS); isempty(a) ? nothing : split(a[1], "=", limit = 2)[2])
only = opt("only") === nothing ? nothing : eval(Meta.parse(opt("only")))
tag = something(opt("tag"), string(rt))
keep(c) = only === nothing || c in only
kinds = filter(a -> !occursin('=', a), ARGS[2:end]); isempty(kinds) && (kinds = ["lin", "cn", "nl"])
const EXTRA = split(get(ENV, "NESL_VX_EXTRA", ""))
const DATR = mkpath(joinpath(DATA, "opt_" * tag))
function vc(name)
    src = joinpath(VCDIR, name, "prog_00001.vc"); dst = joinpath(VCDIR, name, "prog_00001_$(tag).vc")
    write(dst, replace(read(src, String), joinpath(DATA, name * "_") => joinpath(DATR, name * "_")))
    dst
end
const NREP = parse(Int, get(ENV, "NESL_NREP", "2"))
function best(name, ti)
    b = nothing
    for _ in 1:NREP
        v = lastvec(run_vc(rt, vc(name); extra = EXTRA))
        (b === nothing || v[ti] < b[ti]) && (b = v)
    end
    b
end
TROWS = rt in (:cpp_gpu, :cpp_gpu_nodag, :cpp_gpu_t0) ? :cpp_gpu : rt
out = joinpath(NB, "results", "opt_nesl_$(tag).csv")
newfile = !isfile(out)
io = open(out, "a")
newfile && println(io, "kernel,variant,runtime,lines,len,reps,cells,t_setup,t_warm,t_run,Mcell_steps_per_s,chk1,chk2")
function rec(k, v, L, n, R, cells, ts, tw, tr, c1, c2)
    r = @sprintf("%s,%s,%s,%d,%d,%d,%d,%.6g,%.6g,%.6g,%.6g,%.17g,%.17g", k, v, tag, L, n, R, cells, ts, tw, tr,
                 cells * R / tr / 1e6, c1, c2)
    println(r); println(io, r); flush(io)
end
h = 0.02; dt = 0.9 / stability_rho(STAGGERED[:compact4]) * h
S = STAGGERED[:compact4]
# the new kernels are 10-50x faster per step than the scans: more steps per run for a stable timing
reps_opt(R) = 4R
# green_red (k: all terms in one segmented sum) and green_flat (g: one round per term) by default;
# NESL_OPT_ALL=1 adds the nested (f) and six-terms-per-round (j) variants and the any()-per-round Newton
const ALL = get(ENV, "NESL_OPT_ALL", "0") == "1"
const LIN_VARIANTS = vcat([("bench_lin_r", "green_red"), ("bench_lin_f", "green_flat")],
                          ALL ? [("bench_lin_t", "green_nested"), ("bench_lin_f6", "green_flat6")] : [])
const NL_VARIANTS = vcat([("bench_nl_r", "green_red"), ("bench_nl_f", "green_flat")],
                         ALL ? [("bench_nl_t", "green_nested"), ("bench_nl_f6", "green_flat6")] : [])

if "lin" in kinds
    for (L, n) in LIN_CONFIGS, (drv, vname) in LIN_VARIANTS, var in (0, 1)
        keep((L, n)) || continue
        var == 1 && !(n == 256 && L >= 256) && continue
        R = reps_opt(lin_reps(L, n, TROWS))
        wvec(joinpath(DATR, drv * "_i.txt"), [L, n, R, 3, var])
        wvec(joinpath(DATR, drv * "_f.txt"), [h, S.α, S.a, S.b, 0.005])
        v = try best(drv, 3) catch e; @warn "lin $L $n $drv failed" e; continue end
        rec("lin", vname * (var == 1 ? "_ragged" : ""), L, n, R, Int(v[4]), v[1], v[2], v[3], v[5], v[6])
    end
end
if "cn" in kinds
    for M in CN_SIZES
        keep((1, M)) || continue
        R = reps_opt(cn_reps(M, TROWS))
        if ALL
            wvec(joinpath(DATR, "bench_cn_t_i.txt"), [M, R]); wvec(joinpath(DATR, "bench_cn_t_f.txt"), mat_params(dt))
            v = try best("bench_cn_t", 2) catch e; @warn "cn $M failed" e; nothing end
            v === nothing || rec("cn", "newton_masked", 1, M, R, M, 0.0, v[1], v[2], v[4], v[5])
        end
        wvec(joinpath(DATR, "bench_cn_h_i.txt"), [M, R]); wvec(joinpath(DATR, "bench_cn_h_f.txt"), mat_params(dt))
        v = try best("bench_cn_h", 2) catch e; @warn "cn_h $M failed" e; continue end
        rec("cn", "newton_hybrid", 1, M, R, M, 0.0, v[1], v[2], v[4], v[5])
        wvec(joinpath(DATR, "bench_cn_p_i.txt"), [M, R]); wvec(joinpath(DATR, "bench_cn_p_f.txt"), mat_params(dt))
        v = try best("bench_cn_p", 2) catch e; @warn "cn_p $M failed" e; continue end
        rec("cn", "newton_packed_nc", 1, M, R, M, 0.0, v[1], v[2], v[4], v[5])
    end
end
if "nl" in kinds
    for (C, N) in NL_CONFIGS, (drv, vname) in NL_VARIANTS, var in (0, 1)
        keep((C, N)) || continue
        var == 1 && !(N == 256 && C >= 64) && continue
        R = reps_opt(nl_reps(C, N, TROWS))
        wvec(joinpath(DATR, drv * "_i.txt"), [C, N, R, var])
        wvec(joinpath(DATR, drv * "_f.txt"), vcat(mat_params(dt), scheme_params(h, :compact4)))
        v = try best(drv, 3) catch e; @warn "nl $C $N $drv failed" e; continue end
        rec("nl", vname * (var == 1 ? "_ragged" : ""), C, N, R, Int(v[4]), v[1], v[2], v[3], v[5], v[6])
    end
end
# the original kernels (vc/bench_lin rd-scan, vc/bench_cn, vc/bench_nl eo-scan), same reps as
# bench_nesl.jl, re-measured with the current runtime (timer fix) for a like-for-like 'before'
oldok(n) = n <= 4096               # lines >= 65536 failed validation in the original study (DAG fusion bug)
if "lin_old" in kinds
    for (L, n) in LIN_CONFIGS
        (keep((L, n)) && oldok(n)) || continue
        R = lin_reps(L, n, TROWS)
        wvec(joinpath(DATR, "bench_lin_i.txt"), [L, n, R, 1, 0])
        wvec(joinpath(DATR, "bench_lin_f.txt"), [h, S.α, S.a, S.b, 0.005])
        v = try best("bench_lin", 3) catch e; @warn "lin_old $L $n failed" e; continue end
        rec("lin", "rd_scan", L, n, R, Int(v[4]), v[1], v[2], v[3], v[5], v[6])
    end
end
if "cn_old" in kinds
    for M in CN_SIZES
        keep((1, M)) || continue
        R = cn_reps(M, TROWS)
        wvec(joinpath(DATR, "bench_cn_i.txt"), [M, R]); wvec(joinpath(DATR, "bench_cn_f.txt"), mat_params(dt))
        v = try best("bench_cn", 2) catch e; @warn "cn_old $M failed" e; continue end
        rec("cn", "newton", 1, M, R, M, 0.0, v[1], v[2], v[4], v[5])
    end
end
if "nl_old" in kinds
    for (C, N) in NL_CONFIGS
        (keep((C, N)) && oldok(N)) || continue
        R = nl_reps(C, N, TROWS)
        wvec(joinpath(DATR, "bench_nl_i.txt"), [C, N, R, 0])
        wvec(joinpath(DATR, "bench_nl_f.txt"), vcat(mat_params(dt), scheme_params(h, :compact4)))
        v = try best("bench_nl", 3) catch e; @warn "nl_old $C $N failed" e; continue end
        rec("nl", "eo_scan", C, N, R, Int(v[4]), v[1], v[2], v[3], v[5], v[6])
    end
end
close(io)
