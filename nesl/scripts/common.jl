# common.jl -- shared helpers for the NESL/VCODE vs MetaFD experiments.
# Run under the MetaFD project:  julia --project=/scratch1/skoranne/RESEARCH_MM/Research/julia/MetaFD
using MetaFD, Printf

const NB = normpath(joinpath(@__DIR__, ".."))                   # .../Research/nesl
const DATA = joinpath(NB, "data")
const VCDIR = joinpath(NB, "vc")
# The NESL/VCODE tree (vx-cpp, libvxfront.so, rt-julia, cmu-nesl): ENV NESL_HOME, else ~/GITHUB/nesl, else the old
# ~/nesl-mtp worktree (gone on spark since Dec 2026).  Same rule as scripts/yee3d.jl.  Until the fdtd-opt fixes are
# merged and ~/GITHUB/nesl is rebuilt, its 19 Dec vx-cpp leaks GPU memory and gives wrong fields at 64^3: use
# NESL_HOME=/scratch1/skoranne/fdtdopt_builds/r2 for cpp_* runtimes (that build has no rt-julia, so not for jl_*).
const MTP = get(ENV, "NESL_HOME", isdir(joinpath(homedir(), "GITHUB", "nesl")) ? joinpath(homedir(), "GITHUB", "nesl") :
                                  joinpath(homedir(), "nesl-mtp"))
const VXCPP = joinpath(MTP, "build", "aarch64", "vx-cpp")
const LIBFRONT = joinpath(MTP, "build", "aarch64", "libvxfront.so")
const GUARD = "/scratch1/skoranne/RESEARCH_MM/Research/julia/MetaFD/scripts/guard.sh"

"same hash as hrand in src/cfd.nesl (0-based i)"
function hrand(i::Integer, s::Integer)
    u = mod(mod(i + 7s, 46337) * 7919 + 13, 46337)
    v = mod(u * u + 17, 46337)
    w = mod(v * v + 31, 46337)
    w / 46337.0 - 0.5
end

"write a VCODE-readable vector file: ( v1 v2 ... )"
function wvec(path, v)
    open(path, "w") do io
        print(io, "( ")
        for x in v
            x isa Integer ? print(io, x, " ") : @printf(io, "%.17g ", x)
        end
        println(io, ")")
    end
end

"runtime command lines (Cmd) for a .vc file"
function rt_cmd(rt::Symbol, vc; threads = 2, extra = String[])
    if rt === :cpp_gpu
        `$VXCPP --backend=gpu $extra $vc`
    elseif rt === :cpp_gpu_t0
        `$VXCPP --backend=gpu --gpu-threshold=0 $extra $vc`
    elseif rt === :cpp_gpu_nodag
        `$VXCPP --backend=gpu --dag=0 $extra $vc`
    elseif rt === :cpp_cpu_nodag
        `$VXCPP --backend=cpu --dag=0 --threads=$threads $extra $vc`
    elseif rt === :cpp_cpu
        `$VXCPP --backend=cpu --threads=$threads $extra $vc`
    elseif rt === :jl_gpu
        addenv(`julia --project=$(joinpath(MTP, "rt-julia", "gpuenv")) -t $threads -m VCode --backend=gpu $extra $vc`,
               "VX_LIBFRONT" => LIBFRONT)
    elseif rt === :jl_cpu
        addenv(`julia --project=$(joinpath(MTP, "rt-julia")) -t $threads -m VCode --threads=$threads $extra $vc`,
               "VX_LIBFRONT" => LIBFRONT)
    else
        error("rt $rt")
    end
end
isgpu(rt) = rt in (:cpp_gpu, :jl_gpu, :cpp_gpu_nodag, :cpp_gpu_t0)

"Run a .vc (guarded; GPU runs under the shared flock). Returns stdout as String."
function run_vc(rt::Symbol, vc; extra = String[], timeout_s = 900)
    c = rt_cmd(rt, vc; extra = extra)
    full = (isgpu(rt) && get(ENV, "NESL_LOCK_HELD", "0") != "1") ? `flock /tmp/metafd_gpu.lock $GUARD 25 timeout $timeout_s $(c.exec)` :
                       `$GUARD 25 timeout $timeout_s $(c.exec)`
    full = Cmd(full; env = c.env)
    # stdout goes to a file, not a pipe: vx-julia loses output beyond ~512 KB when its stdout is a
    # pipe (C stdio writes on Julia's non-blocking pipe fd), see results/summary.txt
    tmp = tempname(); err = IOBuffer()
    p = run(pipeline(ignorestatus(full); stdout = tmp, stderr = err))
    s = read(tmp, String); rm(tmp; force = true); e = String(take!(err))
    occursin('(', s) && !occursin(')', s) && @warn "truncated output" rt vc length(s) p.exitcode last(s, 200) last(e, 500)
    p.exitcode == 0 || error("runtime $rt failed ($(p.exitcode)) on $vc:\n$(first(e, 3000))\n$(first(s, 2000))")
    s
end

"parse all ( ... ) vectors printed by a VCODE runtime (final stack, bottom to top)"
function parse_vecs(s)
    vs = Vector{Vector{Float64}}()
    i = 1
    while (a = findnext('(', s, i)) !== nothing
        b = findnext(')', s, a)
        b === nothing && break
        push!(vs, [parse(Float64, t) for t in split(SubString(s, a + 1, b - 1))])
        i = b + 1
    end
    vs
end
lastvec(s) = (v = parse_vecs(s); isempty(v) && error("no vector in runtime output: ", first(s, 500)); v[end])

# ---------------------------------------------------------------- materials used everywhere
const MATS = [Material(name = "A", eps_inf = 2.0, poles = [lorentz(1.5, 2π * 1.2, 0.05)], chi2 = 0.0, chi3 = 0.3),
              Material(name = "B", eps_inf = 1.0, poles = [lorentz(0.5, 2π * 0.8, 0.1)], chi2 = 0.05, chi3 = 0.1)]
"flat parameter vector read by mk_tbl in cfd.nesl: dt, then eps chi2 chi3 a0 a1 b0 b1 per material"
function mat_params(dt)
    v = [dt]
    for m in MATS
        p = m.poles[1]
        append!(v, [m.eps_inf, m.chi2, m.chi3, p.a0, p.a1, p.b0, p.b1])
    end
    v
end
"(h, alpha, a, b) appended after the materials: indices 15..18 in NESL (0-based)"
scheme_params(h, s::Symbol) = (S = STAGGERED[s]; [h, S.α, S.a, S.b])

"pointwise CN-ADE + Kerr update, transcribed from step! in src/nlmaxwell1d.jl (one pole, kerr=:pointwise)"
function cn_node_ref(Eo, Dn, F, J, m::Material, dt)
    p = m.poles[1]
    q = 1 + dt * p.b1 / 2 + dt^2 * p.b0 / 4
    q2, dtb0, cE0, cE1, hh = 2 - q, dt * p.b0, dt * p.a0 / 2 - p.a1, dt * p.a0 / 2 + p.a1, dt / 2
    csum = 0.0; ksum = 0.0
    jc = (J * q2 - dtb0 * F + cE0 * Eo) / q
    jk = cE1 / q
    csum += F + hh * (J + jc); ksum += hh * jk
    a = Eo; R = Dn - csum; A = m.eps_inf + ksum; its = 0
    for it in 1:30
        g = A * a + m.chi2 * a^2 + m.chi3 * a^3 - R
        gp = A + 2m.chi2 * a + 3m.chi3 * a^2
        δ = g / gp; a -= δ; its += 1
        abs(δ) < 1e-15 * (1 + abs(a)) && break
    end
    Jn = (J * q2 - dtb0 * F + cE0 * Eo + cE1 * a) / q
    a, F + hh * (J + Jn), Jn, its
end

"initial pulse for the 1D runs"
pulse(N, h; x0 = N * h / 2, w = 0.15 * N * h / 4, f0 = 1.0, amp = 0.4) =
    [amp * exp(-(((i - 1) * h - x0) / w)^2) * cos(2π * f0 * ((i - 1) * h - x0)) for i in 1:N]
matid(N) = [1 + mod(div(i - 1, 16), 2) for i in 1:N]            # 1-based, = 1 + rem(i/16, 2) in NESL

"MetaFD reference run of K periodic compact4 steps from E0 (H=P=J=0)"
function metafd_run(N, h, dt, K, E0; scheme = :compact4)
    st = NLMaxwell1D(N, h, MATS, matid(N); scheme = scheme, periodic = true, dt = dt)
    set_state!(st, E0, zeros(N))
    D0 = copy(st.D)
    for _ in 1:K
        MetaFD.step!(st)
    end
    st, D0
end
