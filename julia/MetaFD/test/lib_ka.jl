# Run KernelAbstractions-CPU workloads in a single-threaded child process.
#
# Why: on the CPU backend every kernel launch spawns Threads tasks. The 2D solvers launch ~10–15 small kernels per time
# step, and with `-t auto` on a loaded machine (load average 40–50) the task scheduling dominates: a 32x32 compact4
# plane-wave run takes ~20 s threaded vs < 1 s with one thread. The results are identical (kernels are element-wise),
# which `t_fdtd2d.jl` checks on a small case (threaded == serial).
#
#   ka_serial("lib_fdtd2d.jl", :fd2_all, args...)  includes test/lib_fdtd2d.jl in `julia -t 1` and returns
#   fd2_all(args...) (via Serialization; return plain Dicts/arrays). MF_KA_INPROCESS=1 runs it in this process instead.
using Serialization

isdefined(Main, :KA_INPROCESS) || (const KA_INPROCESS = get(ENV, "MF_KA_INPROCESS", "") == "1" || Threads.nthreads() == 1)

function ka_serial(lib::AbstractString, f::Symbol, args...)
    if KA_INPROCESS
        include(joinpath(@__DIR__, lib))
        return Base.invokelatest(getfield(Main, f), args...)
    end
    dir = mktempdir()
    a = joinpath(dir, "args.jls"); o = joinpath(dir, "out.jls"); s = joinpath(dir, "run.jl")
    serialize(a, args)
    write(s, """
        ENV["GKSwstype"] = "100"
        using MetaFD, KernelAbstractions, Serialization, Printf
        include($(repr(joinpath(@__DIR__, lib))))
        args = deserialize($(repr(a)))
        serialize($(repr(o)), $(f)(args...))
        """)
    t0 = time()
    run(`$(Base.julia_cmd()) -t 1 --project=$(MF_ROOT) $s`)
    @info @sprintf("ka_serial %s.%s: %.1f s (child julia -t 1)", lib, f, time() - t0)
    deserialize(o)
end

if !isdefined(Main, :_KA_CACHE)
    const _KA_CACHE = Dict{Any, Any}()
end
"Memoised ka_serial: the first test file that needs the shared 2D workload computes it, the others reuse it."
ka_cached(lib::AbstractString, f::Symbol, args...) = get!(() -> ka_serial(lib, f, args...), _KA_CACHE, (lib, f, args))
