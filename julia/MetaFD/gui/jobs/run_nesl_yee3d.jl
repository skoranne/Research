# Runner for solver `nesl_yee3d`: the 3D Yee FDTD of nesl/src/yee3d.nesl (periodic box, flat NESL vector code)
# compiled to VCODE by nesljl and executed by vx-cpp, with every result checked against the Julia reference in
# jobs/lib/yee3d_ref.jl. Started by the "NESL FDTD" page (gui/server/yee3d_api.jl), which refuses to start it
# while its preflight reports an error.
#   julia --project=julia/MetaFD gui/jobs/run_nesl_yee3d.jl job.json result.json        (a node with the NESL tree)
#
# The NESL sources travel in the job (params.sources: relative path -> text) and are compiled in the job directory,
# so the run does not depend on which checkout the node has. params.nesl_home names the NESL/VCODE tree:
# tools/nesljl.jl, nesljl/, cmu-nesl/, build/<arch>/vx-cpp.
#
# params.mode:
#   "verify"  every field value after 20 steps on three small grids (below and above the runtime's GPU threshold of
#             4096 elements), both precisions, both kernel variants, vacuum and random permittivity
#   "run"     the kernel's own pseudo-random inputs on nx x ny x nz for `steps` steps: rate from the wall-clock
#             difference of `steps` and `steps ÷ 8` steps, energy and six projections against the reference
#   "wave"    a plane-wave eigenmode in a uniform medium (fields fed from files): measured phase advance per step
#             against the Yee dispersion relation and against the exact continuum value
# The GPU lock, the memory guard and the timeout are applied to the whole runner by the Studio job script, so the
# runner takes no lock itself.
include(joinpath(@__DIR__, "lib", "solver_common.jl"))
ensure_threads!(8)
job, out = load_job()
include(joinpath(@__DIR__, "lib", "yee3d_ref.jl"))
using .Yee3DRef

const CANON = "/scratch1/skoranne/RESEARCH_MM/Research/nesl"       # the path the drivers name
const ALLOWED = ("src/yee3d.nesl", "drivers/chk_yee3d.nesl", "drivers/bench_yee3d.nesl", "drivers/run_yee3d.nesl")

function wvec(path, v)
    open(path, "w") do io
        print(io, "( ")
        for x in v
            x isa Integer ? print(io, x, " ") : @printf(io, "%.17g ", x)
        end
        println(io, ")")
    end
end
function parse_vecs(s)
    vs = Vector{Vector{Float64}}(); i = 1
    while (a = findnext('(', s, i)) !== nothing
        b = findnext(')', s, a); b === nothing && break
        t = split(SubString(s, a + 1, b - 1))
        all(x -> tryparse(Float64, x) !== nothing, t) && !isempty(t) && push!(vs, [parse(Float64, x) for x in t])
        i = b + 1
    end
    vs
end
lastvec(s) = (v = parse_vecs(s); isempty(v) && error("no vector in the runtime output: " * first(s, 500)); v[end])
mem_avail() = Sys.islinux() ? parse(Int, split(first(filter(l -> startswith(l, "MemAvailable"), readlines("/proc/meminfo"))))[2]) / 2^20 : NaN

run_job(job, out) do R
    mode = string(param(job, "mode", "run"))
    home = string(param(job, "nesl_home", ""))
    backend = string(param(job, "backend", "gpu"))
    backend in ("gpu", "cpu") || error("backend must be gpu or cpu")
    arch = Sys.ARCH === :aarch64 ? "aarch64" : string(Sys.ARCH)
    vx = joinpath(home, "build", arch, "vx-cpp")
    isfile(vx) || error("vx-cpp not found at $(vx): set the NESL build on the NESL FDTD page")
    isfile(joinpath(home, "tools", "nesljl.jl")) || error("tools/nesljl.jl not found under $(home)")
    work = joinpath(dirname(abspath(out)), "nesl"); data = mkpath(joinpath(work, "data"))
    srcs = get(params(job), "sources", nothing)
    srcs isa AbstractDict || error("params.sources is missing: start this solver from the NESL FDTD page")
    for (rel, text) in srcs
        rel in ALLOWED || error("unexpected source file $(rel)")
        mkpath(dirname(joinpath(work, rel))); write(joinpath(work, rel), string(text))
    end
    Y = R["yee"] = Dict{String,Any}("mode" => mode, "backend" => backend, "nesl_home" => home, "vx" => vx,
                                    "threads" => Threads.nthreads())
    julia = joinpath(Sys.BINDIR, Base.julia_exename())
    compiled = Dict{Tuple{String,String},String}()
    function compile(name, prec)
        get!(compiled, (name, prec)) do
            local vc, cmd, log        # these names are also used by the modes below: keep the closure's own
            vc = joinpath(mkpath(joinpath(work, "vc", name)), "prog_$(prec).vc")
            cmd = `$(julia) --project=$(joinpath(home, "nesljl")) $(joinpath(home, "tools", "nesljl.jl")) $(joinpath(work, "drivers", name * ".nesl")) --quiet -o $(vc) --subst $(CANON)=$(work)`
            prec == "fp32" && (cmd = `$cmd --precision=fp32`)
            progress("compiling $(name) at $(prec) with nesljl")
            log = read(ignorestatus(Cmd(cmd; dir = joinpath(home, "cmu-nesl"))), String)
            isfile(vc) || error("nesljl did not produce $(vc):\n" * last(log, 3000))
            vc
        end
    end
    "run a .vc: (stdout, wall seconds of the runtime process, largest drop of host MemAvailable in GiB)"
    function vxrun(vc)
        local base, c, tmp, err, m0, mmin, p, s, e, w
        base = backend == "gpu" ? `$(vx) --backend=gpu $(vc)` : `$(vx) --backend=cpu --threads=$(Threads.nthreads()) $(vc)`
        c = `bash -c 's=$(date +%s.%N); "$@"; rc=$?; echo "WALL $s $(date +%s.%N)"; exit $rc' _ $(base)`
        tmp = tempname(); err = tempname()
        m0 = mem_avail(); mmin = m0
        p = run(pipeline(ignorestatus(c); stdout = tmp, stderr = err); wait = false)
        while process_running(p)
            mmin = min(mmin, mem_avail()); sleep(0.1)
        end
        s = read(tmp, String); e = read(err, String); rm(tmp; force = true); rm(err; force = true)
        p.exitcode == 0 || error("vx-cpp failed (exit $(p.exitcode)):\n$(last(e, 3000))\n$(last(s, 1500))")
        w = match(r"WALL ([0-9.]+) ([0-9.]+)", s)
        s, parse(Float64, w[2]) - parse(Float64, w[1]), m0 - mmin
    end

    if mode == "verify"
        k, c = 20, 0.5
        rows = Any[]; bad = 0
        for (nx, ny, nz) in ((12, 10, 8), (24, 20, 16), (48, 40, 36)), prec in ("fp64", "fp32"), var in (0, 1), vac in (1, 0)
            T = prec == "fp32" ? Float32 : Float64
            wvec(joinpath(data, "chk_yee3d_i.txt"), [nx, ny, nz, k, var, vac]); wvec(joinpath(data, "chk_yee3d_f.txt"), [c])
            v = lastvec(vxrun(compile("chk_yee3d", prec))[1])
            st, ce = yee_inputs(T, nx, ny, nz, c, vac)
            yee_run!(st, ce, T(c), k)
            r = Float64.(vcat(vec.(st)...))
            err = length(v) == length(r) ? maximum(abs.(v .- r)) : Inf
            tol = prec == "fp32" ? 2e-5 : 1e-13
            ok = err <= tol; bad += !ok
            push!(rows, Dict("grid" => "$(nx)x$(ny)x$(nz)", "cells" => nx * ny * nz, "prec" => prec, "variant" => var,
                             "medium" => vac == 1 ? "vacuum" : "eps", "max_abs_err" => err, "tol" => tol, "ok" => ok))
            progress(@sprintf("%-9s %s variant %d %-6s max abs error %.3g %s", "$(nx)x$(ny)x$(nz)", prec, var, vac == 1 ? "vacuum" : "eps", err, ok ? "ok" : "FAILED"))
        end
        Y["rows"] = rows
        R["metrics"]["rows"] = length(rows); R["metrics"]["failed"] = bad
        note!(R, "every field value after $(k) steps against the Julia reference; tolerances 1e-13 (fp64) and 2e-5 (fp32)")
        bad == 0 || error("verification FAILED on $(bad) of $(length(rows)) rows: do not use this build")

    elseif mode == "run"
        nx = param(job, "nx", 64); ny = param(job, "ny", 64); nz = param(job, "nz", 64)
        r = param(job, "steps", 64); c = param(job, "S", 0.5)
        prec = string(param(job, "prec", "fp64")); var = param(job, "variant", 0)
        vac = string(param(job, "medium", "vacuum")) == "vacuum" ? 1 : 0
        nrep = param(job, "nrep", 2); validate = param(job, "validate", true)
        T = prec == "fp32" ? Float32 : Float64
        n = nx * ny * nz; r0 = max(1, r ÷ 8)
        vc = compile("bench_yee3d", prec)
        mdrop = 0.0
        function timed(steps)
            local best, s, w, dm
            wvec(joinpath(data, "bench_yee3d_i.txt"), [nx, ny, nz, steps, var, vac]); wvec(joinpath(data, "bench_yee3d_f.txt"), [c])
            best = nothing
            for _ in 1:nrep
                s, w, dm = vxrun(vc)
                mdrop = max(mdrop, dm)
                (best === nothing || w < best[2]) && (best = (lastvec(s), w))
            end
            progress(@sprintf("%d steps: wall %.3f s", steps, best[2]))
            best
        end
        _, w0 = timed(r0); b, w = timed(r)
        length(b) >= 15 || error("unexpected runtime output: $(length(b)) values")
        rate = n * (r - r0) / (w - w0) / 1e9
        Y["grid"] = [nx, ny, nz]; Y["cells"] = n; Y["steps"] = r; Y["prec"] = prec; Y["variant"] = var
        Y["medium"] = vac == 1 ? "vacuum" : "eps"; Y["S"] = c
        Y["wall_s"] = w; Y["wall_short_s"] = w0; Y["timer_rate_gcs"] = n * r / b[3] / 1e9
        Y["energy0"] = b[7]; Y["energy_drift"] = b[9] / b[7] - 1
        Y["mem_drop_gb"] = mdrop
        resolved = w > 1.5w0
        erel = NaN
        if validate
            progress("reference run on $(Threads.nthreads()) CPU threads")
            tr = @elapsed begin
                st, ce = yee_inputs(T, nx, ny, nz, c, vac)
                yee_run!(st, ce, T(c), r)
            end
            eref = yee_energy(st, ce, c); erel = abs(b[9] - eref) / eref
            pr, ps = yee_proj(st)
            erel = max(erel, maximum(abs.(b[10:15] .- pr) ./ ps))
            Y["reference_s"] = tr
        end
        tol = prec == "fp32" ? 1e-4 : 1e-9
        Y["state_rel_err"] = erel; Y["tol"] = tol
        verdict = !validate ? "UNVALIDATED" : erel > tol ? "WRONG" : !resolved ? "UNRESOLVED" : "ok"
        Y["verdict"] = verdict
        R["metrics"]["rate_gcs"] = rate; R["metrics"]["state_rel_err"] = erel
        R["metrics"]["mem_drop_gb"] = mdrop; R["metrics"]["energy_drift"] = Y["energy_drift"]
        progress(@sprintf("%.3f G cell-steps/s, state error %.3g, %s", rate, erel, verdict))
        verdict == "UNRESOLVED" && warn!(R, @sprintf("the %d-step run took %.2f s and the %d-step run %.2f s: start-up dominates, the rate is not resolved; use more steps", r, w, r0, w0))
        verdict == "UNVALIDATED" && warn!(R, "the result was not compared with the reference: this rate must not be quoted")
        verdict == "WRONG" && error(@sprintf("the NESL/VCODE result is WRONG: state error %.3g against a tolerance of %.0e", erel, tol))

    elseif mode == "wave"
        nx = param(job, "nx", 64); ny = param(job, "ny", 8); nz = param(job, "nz", 8)
        k = param(job, "steps", 64); S = param(job, "S", 0.5); m = param(job, "periods", 4); eps = param(job, "eps", 1.0)
        prec = string(param(job, "prec", "fp64")); var = param(job, "variant", 0)
        T = prec == "fp32" ? Float32 : Float64
        st, ce, c, wnum = plane_wave(T, nx, ny, nz, m, eps, S)
        for (name, a) in zip(("ex", "ey", "ez", "hx", "hy", "hz", "cx", "cy", "cz"), (st..., ce...))
            wvec(joinpath(data, "run_yee3d_$(name).txt"), Float64.(vec(a)))
        end
        wvec(joinpath(data, "run_yee3d_i.txt"), [nx, ny, nz, k, var]); wvec(joinpath(data, "run_yee3d_f.txt"), [Float64(c)])
        s, w, dm = vxrun(compile("run_yee3d", prec))
        v = lastvec(s); n = nx * ny * nz
        length(v) == 6n || error("unexpected runtime output: $(length(v)) values for $(6n)")
        ey = reshape(v[n+1:2n], nx, ny, nz)
        ref = yee_run!(st, ce, c, k)
        err = maximum(abs.(v .- Float64.(vcat(vec.(ref)...))))
        # phase advance per step, unwrapped with the predicted value
        ph = -mode_phase(ey, m); tot = k * wnum
        ph += 2π * round((tot - ph) / 2π)
        wmeas = ph / k
        wexact = 2π * m / nx * S / sqrt(eps)                 # continuum: w dt = k h S / n
        Y["grid"] = [nx, ny, nz]; Y["steps"] = k; Y["prec"] = prec; Y["variant"] = var; Y["S"] = S; Y["eps"] = eps
        Y["points_per_wavelength"] = nx / m
        Y["w_measured"] = wmeas; Y["w_yee"] = wnum; Y["w_exact"] = wexact
        Y["vp_error_measured"] = wmeas / wexact - 1; Y["vp_error_yee"] = wnum / wexact - 1
        Y["max_abs_err"] = err; Y["wall_s"] = w; Y["mem_drop_gb"] = dm
        tol = prec == "fp32" ? 2e-4 : 1e-11
        Y["tol"] = tol; Y["verdict"] = err <= tol ? "ok" : "WRONG"
        R["metrics"]["vp_error_measured"] = Y["vp_error_measured"]; R["metrics"]["vp_error_yee"] = Y["vp_error_yee"]
        R["metrics"]["max_abs_err"] = err
        progress(@sprintf("phase velocity error: measured %.4e, Yee dispersion relation %.4e; field error %.3g", Y["vp_error_measured"], Y["vp_error_yee"], err))
        err <= tol || error(@sprintf("the NESL/VCODE fields differ from the reference by %.3g (tolerance %.0e)", err, tol))
    else
        error("unknown mode $(mode)")
    end
end
