# NESL FDTD page: the 3D Yee kernel of nesl/src/yee3d.nesl on a VCODE runtime (vx-cpp), with a preflight that
# checks a run BEFORE it is started and a job runner (jobs/run_nesl_yee3d.jl) that checks every result AFTER it.
#
#   GET  /api/yee3d/defaults                 default configuration, builds, modes, published Kronos rates
#   POST /api/yee3d/preflight {cfg}          derived numbers + a list of checks {id, level, title, detail, fix}
#   POST /api/yee3d/start     {cfg}          runs the preflight again; refuses (400) while any check is an error
#   GET  /api/yee3d/bench                    measured rates (nesl/results/yee3d_bench_*.csv) and the Kronos table
#   POST /api/yee3d/wave_local {cfg}         the plane-wave test on the Julia reference kernel, in this process
#   GET  /api/yee3d/node?node=spark          live state of the node: free memory, GPU lock, GPU processes, builds
#
# cfg: mode (verify | run | wave), build (id in data/nesl/yee3d.json), node, backend (gpu | cpu), nx ny nz, steps,
#      S (Courant number c0 dt / h), prec (fp64 | fp32), variant (0 | 1), medium (vacuum | eps), lambda_um, h_nm,
#      n_max (physical grid being planned), periods and eps (wave mode), mem_avail_gb and gpu_lock (from /api/yee3d/node).
#
# What the kernel is: a periodic box, no absorbing layer, no source, no monitor; inputs are the kernel's own
# pseudo-random fields (verify, run) or a plane-wave eigenmode fed from files (wave). The preflight says so.
# The facts the checks use (validated and defective builds, memory model, thresholds) are in data/nesl/yee3d.json.

include(joinpath(GUI_ROOT, "jobs", "lib", "yee3d_ref.jl"))          # module Yee3DRef: the Julia reference kernel

const YEE_FILE = joinpath(GUI_ROOT, "data", "nesl", "yee3d.json")
const NESL_ROOT = joinpath(REPO_ROOT, "nesl")
const YEE_SOURCES = ("src/yee3d.nesl", "drivers/chk_yee3d.nesl", "drivers/bench_yee3d.nesl", "drivers/run_yee3d.nesl")
const YEE_C0_UM_FS = 0.299792458
yee_facts() = JSON.parsefile(YEE_FILE)

# Two registrations of the same runner: the job script takes the GPU lock for a solver with gpu = true, and a CPU-backend
# run must not queue behind other people's GPU jobs.
for (id, gpu, what) in (("nesl_yee3d", true, "GPU backend, under the GPU lock"), ("nesl_yee3d_cpu", false, "CPU backend"))
    register_solver!(id; label = "NESL/VCODE 3D Yee FDTD (periodic box, $(gpu ? "GPU" : "CPU"))", lang = :julia, script = "run_nesl_yee3d.jl",
        gpu = gpu, nodes = ["spark"], kinds = ["box"], timeout_s = 1800, outputs = ["rate_gcs", "state_rel_err"], applies = ["box"],
        description = "nesl/src/yee3d.nesl compiled to VCODE by nesljl and run on vx-cpp ($(what)); every result is compared with the Julia " *
                      "reference. Started from the NESL FDTD page, which checks the run first (it takes no structure).")
end

# ---------------------------------------------------------------- numerics of the scheme
"""Phase advance per step, w = omega dt, of a plane wave with k h = `kh` (per axis) in a medium of index `n` at Courant
number `S`: sin(w/2) = (S/n) sqrt(sum sin^2(kh_i / 2)). NaN when the mode is unstable."""
function yee_w(kh, S, n)
    q = S / n * sqrt(sum(x -> sin(x / 2)^2, kh))
    q <= 1 ? 2asin(q) : NaN
end
"numerical over exact phase velocity, minus 1, at `N` points per wavelength in the medium, for propagation along `dir`"
function yee_vp_error(N, S, n; dir = (1.0, 0.0, 0.0))
    d = collect(Float64, dir) ./ norm(collect(Float64, dir)); k = 2π / N
    yee_w(k .* d, S, n) / (k * S / n) - 1
end
"largest stable Courant number: n_min / sqrt(number of axes with more than one cell)"
yee_cfl_limit(dims, nmin) = nmin / sqrt(max(1, count(>(1), dims)))
"points per wavelength that keep the on-axis phase-velocity error below `tol` (leading order (pi^2/6)(1 - (S/n)^2) / N^2)"
yee_ppw_for(tol, S, n) = sqrt(π^2 / 6 * max(1 - (S / n)^2, 1e-9) / tol)

"host + device memory of one run in GiB (the node has unified memory): model of data/nesl/yee3d.json"
function yee_memory_gb(cells, prec, variant, validate, facts)
    w = prec == "fp32" ? 4 : 8
    mm = facts["memory_model"]
    idx = (variant == 0 ? 6 : 1) * mm["index_bytes"]
    run = cells * (w * (9 + mm["step_copies"]) + idx)
    ref = validate ? cells * w * 9 : 0
    mm["fixed_gb"] + (mm["safety"] * run + ref) / 2^30
end

# ---------------------------------------------------------------- measured rates
const YEE_LABELS = [("cpp_gpu", "NESL/VCODE (GPU)"), ("cpp_cpu", "NESL/VCODE (CPU)"), ("ka_gpu_fused", "hand-fused KernelAbstractions (GPU)"),
                    ("ka_gpu_metafd", "MetaFD FDTD3D yee2 (GPU)"), ("khronos", "Khronos.jl (GPU)"), ("meep", "MEEP (CPU, one process)")]
yee_label(rt) = (k = findfirst(p -> startswith(rt, p[1]), YEE_LABELS); k === nothing ? rt : YEE_LABELS[k][2])
"rows of nesl/results/yee3d_bench_*.csv (the files scripts/yee3d.jl writes)"
function yee_bench_rows(dir = joinpath(NESL_ROOT, "results"))
    rows = Dict{String,Any}[]
    isdir(dir) || return rows
    for f in sort(filter(x -> startswith(x, "yee3d_bench_") && endswith(x, ".csv"), readdir(dir)))
        for l in readlines(joinpath(dir, f))[2:end]
            p = split(l, ",")
            length(p) >= 15 || continue
            rate = tryparse(Float64, p[13]); rate === nothing && continue
            tm = length(p) >= 16 ? tryparse(Float64, p[16]) : nothing
            # shared GPU: a row whose wall-clock rate is more than a quarter away from the program's timer is noise
            quiet = tm === nothing || 0.75 <= rate / tm <= 1 / 0.75
            push!(rows, Dict{String,Any}("runtime" => String(p[1]), "label" => yee_label(p[1]), "prec" => String(p[2]), "variant" => String(p[3]),
                "medium" => String(p[4]), "nx" => parse(Int, p[5]), "ny" => parse(Int, p[6]), "nz" => parse(Int, p[7]),
                "steps" => parse(Int, p[8]), "cells" => parse(Int, p[9]), "rate_gcs" => rate / 1e3,
                "state_rel_err" => tryparse(Float64, p[14]), "valid" => p[15] == "ok" && quiet, "noisy" => p[15] == "ok" && !quiet,
                "timer_gcs" => tm === nothing ? nothing : tm / 1e3, "file" => f))
        end
    end
    rows
end
"measured rate (G cell-steps/s) of the NESL kernel closest in size to `cells`, or the fallback of the data file"
function yee_rate(rows, backend, prec, variant, medium, cells, facts)
    pre = backend == "gpu" ? "cpp_gpu" : "cpp_cpu"
    c = filter(r -> r["valid"] && startswith(r["runtime"], pre) && r["prec"] == prec && r["variant"] == string(variant) && r["medium"] == medium, rows)
    isempty(c) && return Float64(facts["rates_fallback_gcs"][backend]), "no measured row: fallback value"
    r = c[argmin([abs(log(x["cells"] / cells)) for x in c])]
    r["rate_gcs"], "$(r["runtime"]) at $(r["nx"])x$(r["ny"])x$(r["nz"])"
end

# ---------------------------------------------------------------- configuration
const YEE_DEFAULT = Dict{String,Any}("mode" => "run", "build" => "r4", "node" => "spark", "backend" => "gpu", "nx" => 128, "ny" => 128,
    "nz" => 128, "steps" => 2048, "S" => 0.5, "prec" => "fp64", "variant" => 0, "medium" => "vacuum", "lambda_um" => 1.55,
    "h_nm" => 50.0, "n_max" => 1.0, "periods" => 4, "eps" => 2.25, "validate" => true, "mem_avail_gb" => nothing, "gpu_lock" => "")
function yee_cfg(b)
    b = b === nothing ? Dict{String,Any}() : b
    haskey(b, "cfg") && (b = b["cfg"])
    pick(k, allowed) = (v = getstr(b, k, YEE_DEFAULT[k]); v in allowed || throw(ApiError(400, "$(k) must be one of $(join(allowed, ", "))")); v)
    c = Dict{String,Any}("mode" => pick("mode", ("verify", "run", "wave")), "backend" => pick("backend", ("gpu", "cpu")),
        "prec" => pick("prec", ("fp64", "fp32")), "medium" => pick("medium", ("vacuum", "eps")),
        "build" => getstr(b, "build", YEE_DEFAULT["build"]), "node" => getstr(b, "node", YEE_DEFAULT["node"]))
    for k in ("nx", "ny", "nz")
        c[k] = getint(b, k, YEE_DEFAULT[k]; lo = 1, hi = 8192)
    end
    c["steps"] = getint(b, "steps", YEE_DEFAULT["steps"]; lo = 1, hi = 100_000_000)
    c["variant"] = getint(b, "variant", 0; lo = 0, hi = 1)
    c["periods"] = getint(b, "periods", YEE_DEFAULT["periods"]; lo = 1, hi = 4096)
    c["S"] = getnum(b, "S", 0.5; lo = 1e-6, hi = 10.0)
    c["eps"] = getnum(b, "eps", 2.25; lo = 1.0, hi = 1e4)
    c["lambda_um"] = getnum(b, "lambda_um", 1.55; lo = 1e-6, hi = 1e9)
    c["h_nm"] = getnum(b, "h_nm", 50.0; lo = 1e-6, hi = 1e12)
    c["n_max"] = getnum(b, "n_max", 1.0; lo = 1.0, hi = 100.0)
    v = get(b, "validate", true); c["validate"] = v isa Bool ? v : string(v) in ("1", "true")
    m = get(b, "mem_avail_gb", nothing); c["mem_avail_gb"] = m isa Number ? Float64(m) : nothing
    c["gpu_lock"] = getstr(b, "gpu_lock", "")                         # "held" | "free" from /api/yee3d/node, "" when not probed
    c
end

# ---------------------------------------------------------------- preflight
_chk(id, level, title, detail; fix = nothing) = Dict{String,Any}("id" => id, "level" => level, "title" => title, "detail" => detail, "fix" => fix)
_g(x) = @sprintf("%.3g", x)

"""
    yee_preflight(cfg; rows, facts) -> Dict

Everything that can be known about a run before it starts. Levels: `error` (the run would be wrong, unstable, killed
by the memory guard or on a defective build: it is not started), `warn` (it runs, but the result is easy to misuse),
`ok`, `info`. A `fix` is {key: value} to apply to the configuration.
"""
function yee_preflight(c; rows = yee_bench_rows(), facts = yee_facts())
    mode = c["mode"]; S = c["S"]; prec = c["prec"]; var = c["variant"]
    verify = mode == "verify"; wave = mode == "wave"
    dims = verify ? (48, 40, 36) : (c["nx"], c["ny"], c["nz"])
    cells = prod(dims); steps = verify ? 20 : c["steps"]
    Sr = verify ? 0.5 : S
    nmin = 1.0
    nmed = wave ? sqrt(c["eps"]) : c["medium"] == "eps" ? 2.0 : 1.0             # densest medium of the run itself
    wave && (nmin = nmed)
    lim = yee_cfl_limit(dims, nmin)
    node = facts["node"]; checks = Dict{String,Any}[]
    add(a...; k...) = push!(checks, _chk(a...; k...))

    # 1. the build
    bi = findfirst(b -> b["id"] == c["build"], facts["builds"])
    if bi === nothing
        add("build", "error", "Unknown NESL build", "No build `$(c["build"])` in data/nesl/yee3d.json.")
    else
        b = facts["builds"][bi]
        b["status"] == "bad" && add("build", "error", "This build gives wrong results", "$(b["label"]): $(b["evidence"])";
                                    fix = Dict("build" => facts["default_build"]))
        b["status"] == "unverified" && add("build", verify ? "info" : "warn", "This build has not been verified",
            "$(b["evidence"])" * (verify ? " This run is that verification." : " Run the Verify mode on it before you trust a number from it."))
        b["status"] == "validated" && add("build", "ok", "Validated build", b["evidence"])
    end

    # 2. stability
    if Sr > lim * (1 + 1e-12)
        add("cfl", "error", "Unstable time step",
            "Courant number S = c0 dt / h = $(_g(Sr)) is above the limit $(_g(lim)) = n_min / sqrt($(count(>(1), dims))) of the Yee scheme on this grid " *
            "(n_min = $(_g(nmin))). The shortest waves grow by a fixed factor every step and the fields overflow.";
            fix = Dict("S" => floor(0.95lim; digits = 3)))
    elseif Sr > 0.98lim
        add("cfl", "warn", "Time step at the stability limit", "S = $(_g(Sr)) is within 2% of the limit $(_g(lim)). Any denser medium or " *
            "rounding puts the shortest waves on the limit; use S ≤ $(_g(floor(0.95lim; digits = 3))).";
            fix = Dict("S" => floor(0.95lim; digits = 3)))
    else
        add("cfl", "ok", "Stable time step", "S = $(_g(Sr)), limit $(_g(lim)) (margin $(_g(100 * (1 - Sr / lim)))%).")
    end

    # 3. resolution and numerical dispersion
    ppw = wave ? c["nx"] / c["periods"] : 1e3 * c["lambda_um"] / (c["n_max"] * c["h_nm"])
    nphys = wave ? nmed : c["n_max"]
    eax = yee_vp_error(ppw, Sr, nphys); edi = yee_vp_error(ppw, Sr, nphys; dir = (1.0, 1.0, 1.0))
    need = yee_ppw_for(1e-3, Sr, nphys)
    what = wave ? "this test" : "the physical grid you plan (λ = $(_g(c["lambda_um"])) µm, h = $(_g(c["h_nm"])) nm, n_max = $(_g(c["n_max"])))"
    if !verify
        d = "$(_g(ppw)) points per wavelength in the densest medium for $(what): the phase velocity is wrong by $(_g(100eax))% along an " *
            "axis and $(_g(100edi))% along the diagonal. 0.1% needs $(_g(ceil(need))) points."
        if ppw < 2
            add("resolution", "error", "Below the sampling limit", d * " With fewer than 2 points per wavelength the wave cannot be represented at all.";
                fix = wave ? Dict("periods" => max(1, c["nx"] ÷ 20)) : Dict("h_nm" => 1e3 * c["lambda_um"] / (c["n_max"] * 20)))
        elseif ppw < 10
            add("resolution", "warn", "Coarse grid", d * " Below 10 points the error is several per cent per wavelength travelled.";
                fix = wave ? Dict("periods" => max(1, c["nx"] ÷ 20)) : Dict("h_nm" => round(1e3 * c["lambda_um"] / (c["n_max"] * 20); sigdigits = 3)))
        else
            add("resolution", "ok", ppw >= 20 ? "Well resolved" : "Resolved", d)
        end
        # phase error accumulated over the run
        nwl = steps * Sr / (nphys * ppw)                    # wavelengths travelled in the medium
        dphi = 2π * nwl * abs(eax)
        if wave || mode == "run"
            lvl = wave && dphi > 0.5 ? "warn" : "info"
            add("phase", lvl, "Phase error over the run", "$(steps) steps carry light $(_g(nwl)) wavelengths; the on-axis phase error " *
                "accumulates to $(_g(dphi)) rad ($(_g(dphi * 180 / π))°)." * (dphi > 0.5 ? " Interference and resonance positions will be visibly off." : ""))
        end
    end

    # 4. what the kernel is
    add("scope", "info", "Periodic box only", "The NESL kernel has no absorbing boundary, no source and no monitor: fields that leave one face " *
        "re-enter through the opposite one after $(_g(maximum(dims) * nmed / Sr)) steps along the longest side. Waveguide, antenna and resonator " *
        "studies (the gallery photonics cases) need the MetaFD FDTD solvers, not this kernel.")

    # 5. device and size
    if c["backend"] == "gpu" && cells < node["gpu_threshold_elements"]
        add("gpu_threshold", "warn", "Too small to reach the GPU", "$(cells) cells is below the runtime's threshold of " *
            "$(node["gpu_threshold_elements"]) elements: vx-cpp keeps these vectors on the host, so the run does not exercise the GPU kernels.";
            fix = Dict("nx" => 24, "ny" => 20, "nz" => 16))
    end
    if mode == "run" && c["backend"] == "gpu" && cells < 128^3
        add("cache", "warn", "Not a representative throughput", "$(cells) cells fit in the GB10's cache: the hand-fused kernel does 13.2 G cell-steps/s " *
            "at 64^3 and 2.6 at 128^3. Quote rates from 128^3 up, preferably 256^3.";
            fix = Dict("nx" => 128, "ny" => 128, "nz" => 128))
    end
    mem = yee_memory_gb(cells, prec, var, c["validate"] && mode != "verify", facts)
    if !verify
        ma = c["mem_avail_gb"]; guard = node["guard_gb"]
        base = "Estimated $(_g(mem)) GB of the node's unified memory ($(prec), variant $(var)" * (c["validate"] ? ", with the CPU reference" : "") * ")."
        if ma === nothing
            add("memory", mem > 40 ? "warn" : "info", "Memory", base * " Free memory on the node is not known: use Probe node. The guard stops the job when less than $(guard) GB stays free.")
        elseif mem > ma - guard
            add("memory", "error", "Will be killed by the memory guard", base * " The node has $(_g(ma)) GB available and the guard stops the job below " *
                "$(guard) GB, so only $(_g(max(0, ma - guard))) GB can be used.";
                fix = prec == "fp64" ? Dict("prec" => "fp32") : var == 0 ? Dict("variant" => 1) : nothing)
        elseif mem > 0.7 * (ma - guard)
            add("memory", "warn", "Little memory headroom", base * " Available $(_g(ma)) GB, guard $(guard) GB: another tenant's allocation can get this run killed.")
        else
            add("memory", "ok", "Memory fits", base * " Available $(_g(ma)) GB, guard $(guard) GB.")
        end
        cells > node["repo_default_max_cells"] && add("size_rule", "info", "Above the repository's default size",
            "nesl/scripts/configs.jl keeps problems at or below 2^20 cells on the shared node; this run has $(cells). Larger grids are allowed for this kernel when the memory check passes.")
    end
    c["backend"] == "gpu" && c["gpu_lock"] == "held" && add("queue", "warn", "The GPU is busy", "Another job holds the node's GPU lock. This job will wait " *
        "for it, for as long as that takes (the time limit starts when the lock is taken). Cancel it on the Jobs page if you do not want to wait; " *
        "a CPU-backend run does not queue.")
    if wave && cells > 2^20
        add("wave_io", "error", "Too large for the plane-wave test", "The test feeds nine vectors of $(cells) values through text files. Keep it at or below 2^20 cells " *
            "(a thin box, e.g. $(c["nx"])x8x8, tests the same physics)."; fix = Dict("ny" => 8, "nz" => 8))
    end
    if wave && c["periods"] > c["nx"] ÷ 2
        add("wave_periods", "error", "More periods than the grid can hold", "$(c["periods"]) periods on $(c["nx"]) cells is above the sampling limit of nx / 2.";
            fix = Dict("periods" => max(1, c["nx"] ÷ 20)))
    end

    # 6. precision and kernel variant
    if prec == "fp32" && !verify
        f = facts["fp32"]; est = f["err_per_sqrt_step"] * sqrt(steps)
        if est > f["tol"]
            add("fp32", "error", "Single precision will fail validation", "Rounding grows like sqrt(steps): about $(_g(est)) after $(steps) steps, above the validation " *
                "tolerance of $(_g(f["tol"])). Use fp64."; fix = Dict("prec" => "fp64"))
        else
            add("fp32", est > 0.1 * f["tol"] ? "warn" : "info", "Single precision", "Expected rounding error about $(_g(est)) after $(steps) steps (tolerance $(_g(f["tol"])); " *
                "$(f["evidence"])). On this runtime fp32 is not faster than fp64 yet (0.61 against 0.68 G cell-steps/s at 128^3): it halves the memory, nothing more.")
        end
    end
    var == 1 && !verify && add("variant", "info", "Kernel variant 1", "Indices are recomputed in the kernels instead of read from six index vectors: " *
        "40 bytes per cell less memory, but it has not been faster than variant 0 in any measured row.")

    # 7. timing
    rate, rsrc = yee_rate(rows, c["backend"], prec, var, wave ? "vacuum" : c["medium"], cells, facts)
    trun = cells * steps / (rate * 1e9)
    tref = c["validate"] && !verify ? cells * steps / (facts["rates_fallback_gcs"]["reference_cpu"] * 1e9) : 0.0
    total = verify ? 120.0 : 40.0 + (mode == "run" ? 2.25trun : trun) + tref
    if mode == "run"
        if steps < 16
            add("timing", "error", "Too few steps to time", "The rate is the difference between a $(steps)-step run and a $(max(1, steps ÷ 8))-step run; use at least 16 steps.";
                fix = Dict("steps" => 64))
        elseif trun < 1.0
            want = 2^ceil(Int, log2(2.0 * rate * 1e9 / cells))
            add("timing", "warn", "Rate will not be resolved", "At about $(_g(rate)) G cell-steps/s ($(rsrc)) the timed part lasts $(_g(trun)) s, comparable to start-up. " *
                "A run counts only when it takes at least 1.5 times as long as the short run."; fix = Dict("steps" => want))
        else
            add("timing", "ok", "Timing", "About $(_g(trun)) s per timed run at $(_g(rate)) G cell-steps/s ($(rsrc)); the rate is taken from the wall-clock difference of " *
                "$(steps) and $(steps ÷ 8) steps, because the program's own timer once reported 27 G cell-steps/s for a 1.3 G kernel.")
        end
        c["validate"] || add("validate", "warn", "Result will not be validated", "Without the reference run the rate is marked UNVALIDATED and must not be quoted: " *
            "a defective build produced plausible rates from wrong fields.")
    end
    if total > 0.8 * facts["runner_timeout_s"]
        add("timeout", "error", "Will not finish in the job's time limit", "Estimated $(_g(total)) s (runs $(_g(trun)) s each, CPU reference $(_g(tref)) s) against a limit of " *
            "$(facts["runner_timeout_s"]) s. The GPU lock is held for the whole job."; fix = Dict("steps" => max(16, steps ÷ 4)))
    elseif tref > 300
        add("timeout", "warn", "Long reference run", "The CPU reference needs about $(_g(tref)) s and the job holds the GPU lock meanwhile.")
    end

    ne = count(x -> x["level"] == "error", checks); nw = count(x -> x["level"] == "warn", checks)
    Ns = collect(4.0:1.0:60.0)
    Dict{String,Any}("cfg" => c, "checks" => checks, "n_error" => ne, "n_warn" => nw,
        "verdict" => ne > 0 ? "blocked" : nw > 0 ? "warnings" : "ready",
        "derived" => Dict{String,Any}("cells" => cells, "steps" => steps, "cfl_limit" => lim, "S" => Sr, "ppw" => ppw,
            "dt_fs" => Sr * c["h_nm"] * 1e-3 / YEE_C0_UM_FS, "vp_error_axis" => eax, "vp_error_diag" => edi, "ppw_for_1e-3" => need,
            "memory_gb" => mem, "rate_gcs" => rate, "rate_source" => rsrc, "run_s" => trun, "reference_s" => tref, "total_s" => total,
            "cell_steps" => cells * steps),
        "curve" => Dict("N" => Ns, "axis" => [abs(yee_vp_error(N, Sr, nphys)) for N in Ns],
                        "diag" => [abs(yee_vp_error(N, Sr, nphys; dir = (1.0, 1.0, 1.0))) for N in Ns]))
end

# ---------------------------------------------------------------- start a job
function yee_job_params(c, facts)
    b = facts["builds"][findfirst(x -> x["id"] == c["build"], facts["builds"])]
    srcs = Dict{String,Any}()
    for rel in YEE_SOURCES
        f = joinpath(NESL_ROOT, rel)
        isfile(f) || throw(ApiError(500, "NESL source $(rel) is missing from this checkout"))
        srcs[rel] = read(f, String)
    end
    p = Dict{String,Any}(k => c[k] for k in ("mode", "backend", "nx", "ny", "nz", "steps", "S", "prec", "variant", "medium", "periods", "eps", "validate"))
    p["nesl_home"] = b["nesl_home"]; p["sources"] = srcs
    p
end
"why a run with this preflight is not started (`nothing` when it may start)"
function yee_refusal(pf)
    pf["n_error"] > 0 || return nothing
    bad = [x["title"] for x in pf["checks"] if x["level"] == "error"]
    "not started, the preflight has $(pf["n_error"]) error(s): " * join(bad, "; ")
end
function yee_start(c)
    facts = yee_facts()
    pf = yee_preflight(c; facts = facts)
    why = yee_refusal(pf)
    why === nothing || throw(ApiError(400, why))
    label = c["mode"] == "verify" ? "NESL Yee verify ($(c["build"]), $(c["backend"]))" :
            @sprintf("NESL Yee %s %dx%dx%d %s v%d %s, %d steps (%s)", c["mode"], c["nx"], c["ny"], c["nz"], c["prec"], c["variant"], c["backend"], c["steps"], c["build"])
    j = start_job(c["backend"] == "gpu" ? "nesl_yee3d" : "nesl_yee3d_cpu", c["node"], Dict{String,Any}(), yee_job_params(c, facts); label = label)
    Dict("job" => job_dict(j), "preflight" => pf)
end

# ---------------------------------------------------------------- the plane-wave test on the reference kernel
"The `wave` test of the runner on the Julia reference, in this process: what a correct NESL run must reproduce."
function yee_wave_local(c)
    nx, ny, nz, k, m = c["nx"], c["ny"], c["nz"], c["steps"], c["periods"]
    nx * ny * nz * k <= 4e8 || throw(ApiError(400, "too large for the in-process test: cells x steps must stay below 4e8"))
    m <= nx ÷ 2 || throw(ApiError(400, "periods must be at most nx / 2"))
    S = c["S"]; eps = c["eps"]; n = sqrt(eps)
    S <= yee_cfl_limit((nx, ny, nz), n) * (1 + 1e-12) || throw(ApiError(400, "unstable: S = $(S) is above the limit $(yee_cfl_limit((nx, ny, nz), n))"))
    T = c["prec"] == "fp32" ? Float32 : Float64
    st, ce, cc, w = Yee3DRef.plane_wave(T, nx, ny, nz, m, eps, S)
    e0 = Yee3DRef.yee_energy(st, ce, cc)
    Yee3DRef.yee_run!(st, ce, cc, k)
    ph = -Yee3DRef.mode_phase(st[2], m); ph += 2π * round((k * w - ph) / 2π)
    wex = 2π * m / nx * S / n
    x = collect(0:nx-1)
    Dict("grid" => [nx, ny, nz], "steps" => k, "points_per_wavelength" => nx / m, "w_measured" => ph / k, "w_yee" => w, "w_exact" => wex,
         "vp_error_measured" => ph / k / wex - 1, "vp_error_yee" => w / wex - 1, "energy_drift" => Yee3DRef.yee_energy(st, ce, cc) / e0 - 1,
         "amplitude" => maximum(abs, st[2]), "x" => x, "ey" => Float64.(st[2][:, 1, 1]),
         "ey_exact" => [cos(2π * m * i / nx - k * wex) for i in x], "phase_lag_rad" => k * (wex - ph / k))
end

# ---------------------------------------------------------------- node state
function yee_node(name)
    node = node_cfg(name)
    node["kind"] == "ssh" || return Dict("ok" => false, "detail" => "$(name) is not an ssh node: the NESL toolchain is on spark")
    facts = yee_facts()
    tests = join(["echo \"build:$(b["id"])=\$(test -x $(b["nesl_home"])/build/\$(uname -m)/vx-cpp && date -r $(b["nesl_home"])/build/\$(uname -m)/vx-cpp +%Y-%m-%dT%H:%M || echo missing)\"" for b in facts["builds"]], "\n")
    script = """
        awk '/MemAvailable/{printf "mem=%.1f\\n", \$2/1048576}' /proc/meminfo
        echo "lock=\$(flock -n $(get(node, "gpu_lock", "/tmp/metafd_gpu.lock")) true 2>/dev/null && echo free || echo held)"
        echo "gpuprocs=\$(nvidia-smi --query-compute-apps=pid --format=csv,noheader 2>/dev/null | wc -l)"
        echo "load=\$(cut -d' ' -f1 /proc/loadavg)"
        $(tests)
        """
    code, out = sh_out(`ssh -o BatchMode=yes -o ConnectTimeout=6 $(node["host"]) $(script)`; timeout = 30)
    code == 0 || return Dict("ok" => false, "detail" => "ssh exit $(code): " * first(out, 400))
    kv = Dict{String,String}()
    for l in split(out, '\n')
        m = match(r"^([\w:.-]+)=(.*)$", strip(l)); m === nothing || (kv[m[1]] = strip(m[2]))
    end
    Dict("ok" => true, "node" => name, "mem_avail_gb" => tryparse(Float64, get(kv, "mem", "")), "gpu_lock" => get(kv, "lock", "?"),
         "gpu_processes" => tryparse(Int, get(kv, "gpuprocs", "")), "load" => tryparse(Float64, get(kv, "load", "")),
         "guard_gb" => get(node, "guard_gb", facts["node"]["guard_gb"]),
         "builds" => Dict(b["id"] => get(kv, "build:" * b["id"], "?") for b in facts["builds"]))
end

# ---------------------------------------------------------------- routes
route!("GET", "/api/yee3d/defaults", function (q)
    f = yee_facts()
    Dict("cfg" => YEE_DEFAULT, "builds" => f["builds"], "default_build" => f["default_build"], "node" => f["node"], "kronos" => f["kronos"],
         "modes" => [Dict("id" => "verify", "label" => "Verify the build", "what" => "every field value after 20 steps on three small grids, both precisions and kernel variants, against the Julia reference"),
                     Dict("id" => "wave", "label" => "Plane-wave test", "what" => "a plane-wave eigenmode in a uniform medium: the measured phase velocity against the Yee dispersion relation and the exact value"),
                     Dict("id" => "run", "label" => "Throughput run", "what" => "the kernel's own pseudo-random fields on your grid: rate from a wall-clock difference, state checked against the reference")],
         "sources" => [Dict("path" => rel, "present" => isfile(joinpath(NESL_ROOT, rel))) for rel in YEE_SOURCES])
end)
route!("POST", "/api/yee3d/preflight", (q, b) -> yee_preflight(yee_cfg(b)))
route!("POST", "/api/yee3d/start", (q, b) -> yee_start(yee_cfg(b)))
route!("POST", "/api/yee3d/wave_local", (q, b) -> yee_wave_local(yee_cfg(b)))
route!("GET", "/api/yee3d/node", q -> yee_node(get(q, "node", "spark")))
route!("GET", "/api/yee3d/bench", function (q)
    f = yee_facts(); rows = yee_bench_rows()
    bw = f["node"]["memory_bandwidth_tbs"]; cards = f["kronos"]["cards"]
    per = [c["metalens"] / c["tbs"] for c in cards]
    Dict("rows" => rows, "kronos" => f["kronos"], "node" => f["node"],
         "parity_gcs" => [minimum(per) * bw, maximum(per) * bw],
         "note" => "Rows are a periodic box without absorber, source or monitor; the comparable Kronos scene is the homogeneous cube.")
end)
warmup!(() -> (yee_preflight(yee_cfg(nothing)); yee_wave_local(yee_cfg(Dict("mode" => "wave", "nx" => 16, "ny" => 2, "nz" => 2, "periods" => 1, "steps" => 2))); nothing))
