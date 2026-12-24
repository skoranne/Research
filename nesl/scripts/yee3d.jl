# yee3d.jl -- 3D Yee FDTD written in NESL (src/yee3d.nesl), compiled to VCODE and run on a VCODE runtime:
# correctness against a plain Julia transcription and against MetaFD FDTD3D (scheme yee2), and throughput
# against two KernelAbstractions references on the same GPU and against the rates Kronos published
# (kronosai.co, "The race to the fastest FDTD solver on the planet", 15 Dec 2026).
#
#   julia --project=../julia/MetaFD scripts/yee3d.jl check RT [RT...]        RT = cpp_cpu | cpp_gpu
#   julia --project=../julia/MetaFD scripts/yee3d.jl bench RT [tag=NAME] [sizes=[(64,64,64),...]]
#   julia --project=../julia/MetaFD scripts/yee3d.jl ka   [cpu]              hand-written KA references
#   julia --project=../julia/MetaFD scripts/yee3d.jl summary                 results/yee3d_summary.txt
#
# Environment:
#   NESL_HOME      the NESL/VCODE tree with tools/nesljl.jl, nesljl/, cmu-nesl/, build/<arch>/vx-cpp
#                  (default ~/GITHUB/nesl, else ~/nesl-mtp)
#   NESL_VX_EXTRA  extra vx-cpp flags, e.g. "--fp=fast"
#   NESL_NREP      timed repetitions per row, the fastest is kept (default 2)
#   NESL_LOCK_HELD=1 when the caller already holds /tmp/metafd_gpu.lock
# The drivers name /scratch1/skoranne/RESEARCH_MM/Research/nesl like every driver here; when this checkout
# is somewhere else the path is substituted at compile time. Programs are compiled with nesljl at fp64 and
# at fp32 (PRECISION FP32: 4-byte storage and float registers in the fused kernels).
include(joinpath(@__DIR__, "common.jl"))
using KernelAbstractions
const KA = KernelAbstractions

const NESL_HOME = get(ENV, "NESL_HOME", isdir(joinpath(homedir(), "GITHUB", "nesl")) ? joinpath(homedir(), "GITHUB", "nesl") : MTP)
const ARCHDIR = Sys.ARCH === :aarch64 ? "aarch64" : string(Sys.ARCH)
const VX = joinpath(NESL_HOME, "build", ARCHDIR, "vx-cpp")
const CANON = "/scratch1/skoranne/RESEARCH_MM/Research/nesl"
const RES = joinpath(NB, "results")
const EXTRA = split(get(ENV, "NESL_VX_EXTRA", ""))
const NREP = parse(Int, get(ENV, "NESL_NREP", "2"))
const PRECS = ("fp64", "fp32")

# ------------------------------------------------------------------ compile and run
"compile drivers/NAME.nesl with nesljl at precision prec; the VCODE is kept in vc/NAME/prog_PREC.vc"
function compile(name, prec)
    out = joinpath(mkpath(joinpath(VCDIR, name)), "prog_$(prec).vc")
    src = joinpath(NB, "drivers", name * ".nesl")
    isfile(out) && mtime(out) > max(mtime(src), mtime(joinpath(NB, "src", "yee3d.nesl"))) && return out
    cmd = `$(joinpath(Sys.BINDIR, Base.julia_exename())) --project=$(joinpath(NESL_HOME, "nesljl")) $(joinpath(NESL_HOME, "tools", "nesljl.jl")) $src --quiet -o $out`
    prec == "fp32" && (cmd = `$cmd --precision=fp32`)
    NB == CANON || (cmd = `$cmd --subst $(CANON)=$(NB)`)
    run(Cmd(cmd; dir = joinpath(NESL_HOME, "cmu-nesl")))
    out
end

function vx_cmd(rt, vc)
    rt === :cpp_gpu ? `$VX --backend=gpu $EXTRA $vc` :
    rt === :cpp_cpu ? `$VX --backend=cpu --threads=$(Threads.nthreads()) $EXTRA $vc` : error("rt $rt")
end
"MemAvailable in GiB (Linux), Inf elsewhere"
mem_avail() = Sys.islinux() ? parse(Int, split(first(filter(l -> startswith(l, "MemAvailable"), readlines("/proc/meminfo"))))[2]) / 2^20 : Inf
"wait (at most `maxwait` s) until the shared host has `need` GiB available, so the guard does not kill the run at once"
function wait_mem(need = 30.0; maxwait = 1800)
    t0 = time()
    while mem_avail() < need && time() - t0 < maxwait
        sleep(20)
    end
end
"""run a .vc; GPU runs take the shared GPU lock and the memory guard when the host has them. A run the guard
kills (exit 99: another tenant took the memory) is repeated after the memory is back, up to `tries` times."""
function vx_run(rt, vc; timeout_s = 900, tries = 6)
    # the wall time of the runtime process alone, taken inside the lock and the guard (the guard polls every 2 s)
    c = `bash -c 's=$(date +%s.%N); "$@"; rc=$?; echo "WALL $s $(date +%s.%N)"; exit $rc' _ $(vx_cmd(rt, vc))`
    guarded = Sys.islinux() && isfile(GUARD)
    if guarded
        c = `$GUARD 25 timeout $timeout_s $c`
        rt === :cpp_gpu && get(ENV, "NESL_LOCK_HELD", "0") != "1" && (c = `flock /tmp/metafd_gpu.lock $c`)
    end
    for k in 1:tries
        guarded && wait_mem()
        tmp = tempname(); err = IOBuffer()
        p = run(pipeline(ignorestatus(c); stdout = tmp, stderr = err))
        s = read(tmp, String); rm(tmp; force = true)
        if p.exitcode == 0
            w = match(r"WALL ([0-9.]+) ([0-9.]+)", s)
            return s, parse(Float64, w[2]) - parse(Float64, w[1])
        end
        e = String(take!(err))
        (p.exitcode == 99 && k < tries) || error("runtime $rt failed ($(p.exitcode)) on $vc:\n$(first(e, 3000))\n$(first(s, 2000))")
        @warn "guard killed the run, waiting for memory" k mem_avail()
    end
end

# ------------------------------------------------------------------ reference
# The same arithmetic in the same order as yee_h / yee_e in yee3d.nesl. Arrays are (nx, ny, nz), so the
# column-major linear index is the NESL node id + 1.
sh(a, d) = circshift(a, d)
"the NESL inputs: six hrand fields and the three coefficient arrays c/eps"
function yee_inputs(::Type{T}, nx, ny, nz, c, vac) where {T}
    n = nx * ny * nz
    f(s) = reshape(T[T(T(hrand(q, s) + 0.5) - T(0.5)) for q in 0:n-1], nx, ny, nz)
    st = ntuple(f, 6)
    ce = vac == 1 ? ntuple(_ -> fill(T(c), nx, ny, nz), 3) :
         ntuple(a -> reshape(T[T(c) / (T(2.5) + T(3) * T(hrand(q, 6 + a))) for q in 0:n-1], nx, ny, nz), 3)
    st, ce
end
function yee_ref!(st, ce, c, k)
    ex, ey, ez, hx, hy, hz = st; cx, cy, cz = ce
    for _ in 1:k
        hx .-= c .* ((sh(ez, (0, -1, 0)) .- ez) .- (sh(ey, (0, 0, -1)) .- ey))
        hy .-= c .* ((sh(ex, (0, 0, -1)) .- ex) .- (sh(ez, (-1, 0, 0)) .- ez))
        hz .-= c .* ((sh(ey, (-1, 0, 0)) .- ey) .- (sh(ex, (0, -1, 0)) .- ex))
        ex .+= cx .* ((hz .- sh(hz, (0, 1, 0))) .- (hy .- sh(hy, (0, 0, 1))))
        ey .+= cy .* ((hx .- sh(hx, (0, 0, 1))) .- (hz .- sh(hz, (1, 0, 0))))
        ez .+= cz .* ((hy .- sh(hy, (1, 0, 0))) .- (hx .- sh(hx, (0, 1, 0))))
    end
    st
end
"twice the energy per cell volume, as yee_energy in yee3d.nesl (accumulated in Float64)"
yee_energy(st, ce, c) = sum(i -> sum(Float64.(c ./ ce[i]) .* Float64.(st[i]) .^ 2), 1:3) + sum(i -> sum(Float64.(st[i]) .^ 2), 4:6)

"the six projections of yee_proj in yee3d.nesl, and the sums of |f w| that scale their rounding error"
function yee_proj(st)
    n = length(st[1])
    w(a) = [hrand(q, 10 + a) for q in 0:n-1]
    [sum(Float64.(vec(st[a])) .* w(a)) for a in 1:6], [sum(abs.(Float64.(vec(st[a])) .* w(a))) for a in 1:6]
end

"MetaFD FDTD3D with scheme yee2 on the same vacuum data (CPU, Float64)"
function metafd_yee(nx, ny, nz, c, k)
    isdefined(Main, :FDTD3D) || Base.include(Main, joinpath(@__DIR__, "..", "..", "julia", "MetaFD", "src", "fdtd3d.jl"))
    st0, _ = yee_inputs(Float64, nx, ny, nz, c, 1)
    Base.invokelatest() do
        s = Main.FDTD3D(KA.CPU(), Float64, (nx, ny, nz), 1.0; scheme = :yee2, dt = c)
        for a in 1:3
            copyto!(s.E[a], st0[a]); copyto!(s.H[a], st0[3+a])
        end
        for _ in 1:k
            MetaFD.step!(s)
        end
        (Array.(s.E)..., Array.(s.H)...)
    end
end

# ------------------------------------------------------------------ check
function check(rts, tag = nothing)
    k, c = 20, 0.5
    io = open(joinpath(RES, "yee3d_check_" * something(tag, join(string.(rts), "_")) * ".txt"), "w")
    out(s) = (println(s); println(io, s); flush(io))
    out("3D Yee in NESL (src/yee3d.nesl) vs the Julia transcription, every field value, $k steps, c = dt/h = $c")
    out("variant 0 = neighbour index vectors, 1 = indices recomputed in the kernels; eps: vacuum or random in 1..4")
    out("runtime: $VX")
    ok = true
    # the second grid is above the runtime's GPU threshold of 4096 elements, the third above 65536
    for (nx, ny, nz) in ((12, 10, 8), (24, 20, 16), (48, 40, 36)), rt in rts, prec in PRECS, var in (0, 1), vac in (1, 0)
        T = prec == "fp32" ? Float32 : Float64
        wvec(joinpath(mkpath(DATA), "chk_yee3d_i.txt"), [nx, ny, nz, k, var, vac]); wvec(joinpath(DATA, "chk_yee3d_f.txt"), [c])
        v = lastvec(vx_run(rt, compile("chk_yee3d", prec))[1])
        st, ce = yee_inputs(T, nx, ny, nz, c, vac)
        yee_ref!(st, ce, T(c), k)
        r = Float64.(vcat(vec.(st)...))
        err = length(v) == length(r) ? maximum(abs.(v .- r)) : Inf
        tol = prec == "fp32" ? 2e-5 : 1e-13
        ok &= err <= tol
        out(@sprintf("  %-9s %-8s %s variant %d %-7s max abs error %.3g  (max |field| %.3g, tolerance %.0e) %s", "$(nx)x$(ny)x$(nz)", rt, prec, var,
                     vac == 1 ? "vacuum" : "eps", err, maximum(abs.(r)), tol, err <= tol ? "ok" : "FAILED"))
    end
    nx, ny, nz = 24, 20, 16
    st, ce = yee_inputs(Float64, nx, ny, nz, c, 1)
    yee_ref!(st, ce, c, k)
    for T in (Float64, Float32), vac in (1, 0)
        a, ce = yee_inputs(T, nx, ny, nz, c, vac); yee_ref!(a, ce, T(c), k)
        f, _ = fast_ref(T, nx, ny, nz, k, vac; c = c)
        ef = maximum(maximum(abs.(f[i] .- a[i])) for i in 1:6); ok &= ef == 0
        out(@sprintf("  fused KA kernels on the CPU vs the Julia transcription, %s %s: max abs error %.3g %s", T, vac == 1 ? "vacuum" : "eps", ef, ef == 0 ? "ok" : "FAILED"))
    end
    m = metafd_yee(nx, ny, nz, c, k)
    em = maximum(maximum(abs.(m[i] .- st[i])) for i in 1:6)
    ok &= em <= 1e-12
    out(@sprintf("  Julia transcription vs MetaFD FDTD3D yee2 (CPU, Float64, vacuum): max abs error %.3g %s", em, em <= 1e-12 ? "ok" : "FAILED"))
    close(io)
    ok || error("yee3d check failed")
end

# ------------------------------------------------------------------ benchmark
const SIZES = [(64, 64, 64), (128, 128, 64), (128, 128, 128)]
reps_for(n, target) = clamp(div(target, n), 4, 4000)
const HEADER = "runtime,prec,variant,eps,nx,ny,nz,reps,cells,t_setup,t_warm,t_run,Mcell_steps_per_s,state_rel_err,valid,timer_Mcell_steps_per_s"
"""
The rate is a wall-clock difference: the program is run with `r` steps and with `r ÷ 8` steps, and the rate
is cells * (r - r ÷ 8) / (wall(r) - wall(r ÷ 8)), so start-up, input generation and kernel compilation cancel.
The NESL `time()` region is recorded in the last column only: on the GPU runtime it can stop before the
queued kernels have run, which once gave 27 G cell-steps/s for a grid whose hand-written kernel does 1.3.
"""
function bench(rt, tag, sizes)
    c = 0.5
    out = joinpath(RES, "yee3d_bench_$(tag).csv"); new = !isfile(out)
    io = open(out, "a")
    new && println(io, HEADER)
    for (nx, ny, nz) in sizes, prec in PRECS, var in (0, 1), vac in (1, 0)
        n = nx * ny * nz; r = reps_for(n, rt === :cpp_gpu ? 2^32 : 2^29); r0 = r ÷ 8
        T = prec == "fp32" ? Float32 : Float64
        vc = compile("bench_yee3d", prec)
        function timed(steps)
            wvec(joinpath(mkpath(DATA), "bench_yee3d_i.txt"), [nx, ny, nz, steps, var, vac]); wvec(joinpath(DATA, "bench_yee3d_f.txt"), [c])
            best = nothing
            for _ in 1:NREP
                s, w = vx_run(rt, vc)
                (best === nothing || w < best[2]) && (best = (lastvec(s), w))
            end
            best
        end
        v0, w0 = timed(r0); b, w = timed(r)
        st, ce = fast_ref(T, nx, ny, nz, r, vac; c = c)
        eref = yee_energy(st, ce, c); erel = abs(b[9] - eref) / eref
        pr, ps = yee_proj(st); prel = maximum(abs.(b[10:15] .- pr) ./ ps)       # every value, with sign and position
        erel = max(erel, prel)
        valid = erel <= (prec == "fp32" ? 1e-4 : 1e-9) && w > 1.5w0
        row = @sprintf("%s,%s,%d,%s,%d,%d,%d,%d,%d,%.6g,%.6g,%.6g,%.6g,%.3g,%s,%.6g", tag, prec, var, vac == 1 ? "vacuum" : "eps",
                       nx, ny, nz, r, n, b[1], b[2], w - w0, n * (r - r0) / (w - w0) / 1e6, erel,
                       valid ? "ok" : (w > 1.5w0 ? "WRONG" : "UNRESOLVED"), n * r / b[3] / 1e6)
        println(row); println(io, row); flush(io)
    end
    close(io)
end

# ------------------------------------------------------------------ hand-written KernelAbstractions references
# The whole Yee step as two fused kernels, one launch for the three H components and one for the three E
# components: the fewest passes over memory a one-step kernel can make. This is the reference for what the
# card allows; MetaFD FDTD3D (scheme yee2) is the general solver, with separate derivative, combine and
# constitutive kernels.
@inline wp(i, n) = i == n ? 1 : i + 1
@inline wm(i, n) = i == 1 ? n : i - 1
@kernel function ka_h!(hx, hy, hz, @Const(ex), @Const(ey), @Const(ez), c)
    i, j, k = @index(Global, NTuple)
    nx, ny, nz = size(ex)
    @inbounds begin
        ip = wp(i, nx); jp = wp(j, ny); kp = wp(k, nz)
        hx[i, j, k] -= c * ((ez[i, jp, k] - ez[i, j, k]) - (ey[i, j, kp] - ey[i, j, k]))
        hy[i, j, k] -= c * ((ex[i, j, kp] - ex[i, j, k]) - (ez[ip, j, k] - ez[i, j, k]))
        hz[i, j, k] -= c * ((ey[ip, j, k] - ey[i, j, k]) - (ex[i, jp, k] - ex[i, j, k]))
    end
end
@kernel function ka_e!(ex, ey, ez, @Const(hx), @Const(hy), @Const(hz), @Const(cx), @Const(cy), @Const(cz))
    i, j, k = @index(Global, NTuple)
    nx, ny, nz = size(ex)
    @inbounds begin
        im = wm(i, nx); jm = wm(j, ny); km = wm(k, nz)
        ex[i, j, k] += cx[i, j, k] * ((hz[i, j, k] - hz[i, jm, k]) - (hy[i, j, k] - hy[i, j, km]))
        ey[i, j, k] += cy[i, j, k] * ((hx[i, j, k] - hx[i, j, km]) - (hz[i, j, k] - hz[im, j, k]))
        ez[i, j, k] += cz[i, j, k] * ((hy[i, j, k] - hy[im, j, k]) - (hx[i, j, k] - hx[i, jm, k]))
    end
end
"`warm` untimed steps, then `r` timed steps of the two fused kernels; returns the time and the six host arrays"
function ka_run(backend, ::Type{T}, nx, ny, nz, r, vac; c = 0.5, warm = 0) where {T}
    st0, ce0 = yee_inputs(T, nx, ny, nz, c, vac)
    dev(a) = (d = KA.zeros(backend, T, size(a)...); copyto!(d, a); d)
    ex, ey, ez, hx, hy, hz = dev.(st0); cx, cy, cz = dev.(ce0)
    kh = ka_h!(backend); ke = ka_e!(backend)
    step() = (kh(hx, hy, hz, ex, ey, ez, T(c); ndrange = (nx, ny, nz)); ke(ex, ey, ez, hx, hy, hz, cx, cy, cz; ndrange = (nx, ny, nz)))
    for _ in 1:warm; step(); end
    KA.synchronize(backend)
    t = @elapsed begin
        for _ in 1:r; step(); end
        KA.synchronize(backend)
    end
    t, Array.((ex, ey, ez, hx, hy, hz)), ce0
end
"""The reference for long runs: the fused kernels on CPU threads. `check` shows that they reproduce the
circshift transcription `yee_ref!` exactly, and they are a few hundred times faster than it."""
fast_ref(::Type{T}, nx, ny, nz, r, vac; c = 0.5) where {T} = ka_run(KA.CPU(), T, nx, ny, nz, r, vac; c = c)[2:3]
function ka_metafd(backend, ::Type{T}, nx, ny, nz, r; c = 0.5) where {T}
    isdefined(Main, :FDTD3D) || Base.include(Main, joinpath(@__DIR__, "..", "..", "julia", "MetaFD", "src", "fdtd3d.jl"))
    st0, _ = yee_inputs(T, nx, ny, nz, c, 1)
    Base.invokelatest() do
        s = Main.FDTD3D(backend, T, (nx, ny, nz), 1.0; scheme = :yee2, dt = c)
        for a in 1:3
            copyto!(s.E[a], st0[a]); copyto!(s.H[a], st0[3+a])
        end
        MetaFD.step!(s); KA.synchronize(backend)
        @elapsed begin
            for _ in 1:r; MetaFD.step!(s); end
            KA.synchronize(backend)
        end
    end
end
function ka(force_cpu, sizes)
    # CUDA is loaded by the main block, in a top-level statement of its own, so its methods are visible here
    gpu = !force_cpu && isdefined(Main, :CUDA) && Main.CUDA.functional()
    backend = gpu ? Main.CUDA.CUDABackend() : KA.CPU(); tag = gpu ? "ka_gpu" : "ka_cpu"
    out = joinpath(RES, "yee3d_bench_$(tag).csv"); new = !isfile(out)
    io = open(out, "a")
    new && println(io, HEADER)
    for (nx, ny, nz) in sizes, T in (Float64, Float32)
        n = nx * ny * nz; r = reps_for(n, tag == "ka_gpu" ? 2^32 : 2^28); prec = T == Float32 ? "fp32" : "fp64"
        for vac in (1, 0)
            t = Inf; st = nothing
            for _ in 1:NREP
                tt, st, _ = ka_run(backend, T, nx, ny, nz, r, vac; warm = 1); t = min(t, tt)
            end
            ref, _ = fast_ref(T, nx, ny, nz, r + 1, vac)
            err = maximum(maximum(abs.(st[i] .- ref[i])) for i in 1:6)
            ok = err <= (T == Float32 ? 1e-2 : 1e-9)
            row = @sprintf("%s_fused,%s,-,%s,%d,%d,%d,%d,%d,0,0,%.6g,%.6g,%.3g,%s", tag, prec, vac == 1 ? "vacuum" : "eps", nx, ny, nz,
                           r, n, t, n * r / t / 1e6, err, ok ? "ok" : "WRONG") * ",-"
            println(row); println(io, row); flush(io)
        end
        t = minimum(ka_metafd(backend, T, nx, ny, nz, max(r ÷ 4, 4)) for _ in 1:NREP)
        row = @sprintf("%s_metafd,%s,-,vacuum,%d,%d,%d,%d,%d,0,0,%.6g,%.6g,0,ok,-", tag, prec, nx, ny, nz, max(r ÷ 4, 4), n, t,
                       n * max(r ÷ 4, 4) / t / 1e6)
        println(row); println(io, row); flush(io)
    end
    close(io)
end

# ------------------------------------------------------------------ summary
# Kronos' published one-card rates of its general (one step per pass) kernel, G cell-steps/s, single
# precision, with each card's memory bandwidth in TB/s as the report states it.
const KRONOS = [("A100 80 GB SXM", 2.0, 17.5, 20.1), ("H100 80 GB SXM", 3.35, 29.4, 34.4), ("B200", 7.7, 61.6, 74.2)]
const GB10_BW = 0.273        # TB/s, NVIDIA's figure for the DGX Spark's unified LPDDR5x memory
function summary()
    rows = NamedTuple[]
    for f in filter(x -> startswith(x, "yee3d_bench_") && endswith(x, ".csv"), readdir(RES))
        for l in readlines(joinpath(RES, f))[2:end]
            p = split(l, ",")
            rate = parse(Float64, p[13]); tm = length(p) >= 16 ? tryparse(Float64, p[16]) : nothing
            # on a shared GPU another job can stretch one of the two runs: a row whose wall-clock rate is more than
            # a quarter away from the program's own timer is noise, not a measurement
            quiet = tm === nothing || 0.75 <= rate / tm <= 1 / 0.75
            push!(rows, (rt = p[1], prec = p[2], var = p[3], eps = p[4], dims = "$(p[5])x$(p[6])x$(p[7])", cells = parse(Int, p[9]),
                         rate = rate, ok = p[15] == "ok" && quiet, noisy = p[15] == "ok" && !quiet))
        end
    end
    isempty(rows) && error("no results/yee3d_bench_*.csv")
    io = open(joinpath(RES, "yee3d_summary.txt"), "w")
    out(s = "") = (println(s); println(io, s))
    out("3D Yee FDTD, periodic box: NESL/VCODE (src/yee3d.nesl) vs hand-written KernelAbstractions, G cell-steps/s")
    out("Best valid row of each runtime, precision and grid (fastest variant and medium). '!' = failed validation.")
    best = Dict{Any, Any}()
    for r in rows
        k = (r.rt, r.prec, r.dims); r.ok || continue
        (!haskey(best, k) || r.rate > best[k].rate) && (best[k] = r)
    end
    for k in sort(collect(keys(best)); by = k -> (k[3], k[2], k[1]))
        r = best[k]
        out(@sprintf("  %-13s %-5s %-16s %8.3f   (variant %s, %s)", r.dims, r.prec, r.rt, r.rate / 1e3, r.var, r.eps))
    end
    bad = count(r -> !r.ok && !r.noisy, rows); bad > 0 && out("  ! $bad rows failed validation and are left out")
    nz = count(r -> r.noisy, rows); nz > 0 && out("  ! $nz rows are left out as noisy: wall-clock rate and program timer differ by more than a quarter (shared GPU)")
    out()
    out("Against the published Kronos rates (general kernel, one card, single precision):")
    out("  card             TB/s   metalens 850M cells   homogeneous cube   per TB/s (metalens)")
    for (n, bw, ml, hom) in KRONOS
        out(@sprintf("  %-15s %5.2f   %8.1f              %8.1f           %6.2f", n, bw, ml, hom, ml / bw))
    end
    out(@sprintf("  the same per-TB/s rate on a GB10 (%.3f TB/s) is %.2f to %.2f G cell-steps/s", GB10_BW,
                 minimum(k[3] / k[2] for k in KRONOS) * GB10_BW, maximum(k[3] / k[2] for k in KRONOS) * GB10_BW))
    out("  Rates per grid from 128^3 up (smaller grids sit in the GPU cache and are not comparable); best valid row of each code:")
    labs = (("NESL/VCODE gpu", r -> startswith(r.rt, "cpp_gpu")), ("NESL/VCODE cpu", r -> startswith(r.rt, "cpp_cpu")), ("KA fused", r -> endswith(r.rt, "_fused")),
            ("MetaFD yee2", r -> endswith(r.rt, "_metafd")), ("Khronos.jl", r -> startswith(r.rt, "khronos")), ("MEEP cpu", r -> startswith(r.rt, "meep")))
    for cells in sort(unique(r.cells for r in values(best) if r.cells >= 128^3)), prec in ("fp32", "fp64")
        sel = [r for r in values(best) if r.prec == prec && r.cells == cells]
        isempty(sel) && continue
        out("  $(first(sel).dims) $(prec)")
        for (lab, pred) in labs
            s = filter(pred, sel); isempty(s) && continue
            m = maximum(r -> r.rate, s) / 1e3
            out(@sprintf("    %-15s %7.3f G cell-steps/s = %5.1f%% of the H100 metalens rate, %5.2f per TB/s", lab, m, 100m / 29.4, m / GB10_BW))
        end
    end
    out("khronos_gpu rows: Khronos.jl f8371f1 (Julia 1.10, CUDA.jl 5) on the same grids and inputs, periodic, no PML, run")
    out("separately with /scratch1/skoranne/khronos/kr_bench.jl on spark and converted from its bench_box.csv and bench_big.csv.")
    out("meep rows: MEEP 1.36 (conda, no MPI, double precision, CPU) with julia/MetaFD/meep/box_meep.py: a periodic box with a")
    out("short dipole pulse, rate from MEEP's own stepping time; _t1 and _t8 are OMP_NUM_THREADS (the build does not thread).")
    out("These rows are a periodic box with no absorbing layer, source or monitor: the comparable Kronos scene")
    out("is the homogeneous cube, not the metalens. The Kronos percentages compare single precision on an H100 with")
    out("whatever precision the row has.")
    close(io)
end

# ------------------------------------------------------------------ main
if abspath(PROGRAM_FILE) == @__FILE__
    mode = get(ARGS, 1, "check")
    opt(k) = (a = filter(x -> startswith(x, k * "="), ARGS); isempty(a) ? nothing : split(a[1], "=", limit = 2)[2])
    sizes = opt("sizes") === nothing ? SIZES : eval(Meta.parse(opt("sizes")))
    plain = filter(a -> !occursin('=', a), ARGS[2:end])
    mode == "ka" && !("cpu" in plain) && @eval using CUDA
    mode in ("check", "ka") && include(joinpath(@__DIR__, "..", "..", "julia", "MetaFD", "src", "fdtd3d.jl"))
    if mode == "check"
        Base.invokelatest(check, isempty(plain) ? [:cpp_cpu] : Symbol.(plain), opt("tag"))
    elseif mode == "bench"
        rt = Symbol(get(plain, 1, "cpp_gpu")); bench(rt, something(opt("tag"), string(rt)), sizes)
    elseif mode == "ka"
        Base.invokelatest(ka, "cpu" in plain, sizes)      # CUDA and fdtd3d.jl were loaded just above
    elseif mode == "summary"
        summary()
    else
        error("mode $mode")
    end
end
