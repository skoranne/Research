# EUV photomask forward model by CW complex-field FDTD (src/euv_fdtd.jl) vs FMMAX (euv_bench).
#   julia --project=. scripts/61_euv_fdtd.jl SECTION [args...]
# SECTION:
#   tmm   [cpu]                      planar stacks (open frame / full absorber) vs analytic TMM; yee2 vs compact4,
#                                    h convergence, interface alignment, Float32 vs Float64
#   ls    CASES H1,H2,.. [scheme] [T] [inc]   1D L/S cases vs FMMAX refs (both polarisations, incidence set)
#   ls3d  CASE H [scheme]            2D-periodic case (contact / pillar) vs FMMAX
#   perf  CASE H NB                  time per incidence direction, batch of NB pupil points (pupil32 set)
#   summary                          concatenate results/euv_fdtd/<section>*.txt into summary.txt
# GPU sections fall back to CPU when CUDA is not functional.  Spec: euv_bench/spec.json (ENV EUV_SPEC);
# FMMAX references: euv_bench/refs (ENV EUV_REFS), files <case>__<form>__<trunc>.txt from fmmax_ref.py.
ENV["GKSwstype"] = "100"
using MetaFD, KernelAbstractions, CUDA, LinearAlgebra, Printf, Statistics, FFTW
include(joinpath(@__DIR__, "..", "src", "euv_fdtd.jl"))
using .EUVFDTD
const OUT = joinpath(@__DIR__, "..", "results", "euv_fdtd"); mkpath(OUT)
const SPECF = get(ENV, "EUV_SPEC", joinpath(@__DIR__, "..", "euv_bench", "spec.json"))
const REFS = get(ENV, "EUV_REFS", joinpath(@__DIR__, "..", "euv_bench", "refs"))
const SECTION = isempty(ARGS) ? "tmm" : ARGS[1]
const FORCECPU = "cpu" in ARGS
gpu = CUDA.functional() && !FORCECPU
backend = gpu ? CUDABackend() : CPU()
devname = gpu ? CUDA.name(CUDA.device()) : "CPU $(Threads.nthreads()) threads"
logf = Ref{IOStream}()
say(a...) = (s = string(a...); println(s); println(logf[], s); flush(logf[]))
function section(f, name)
    logf[] = open(joinpath(OUT, "$name.txt"), "w")
    say("# ", name, "   backend: ", devname, "   ", Libc.strftime("%Y-%m-%d %H:%M", time()))
    t = @elapsed f()
    say(@sprintf("[%s done in %.1f s]", name, t)); close(logf[])
end
spec = read_json(SPECF)
k0 = 2π / spec["wavelength"]

# ---------------------------------------------------------------- reference loading
"""
References for a case: FMMAX files <case>__<form>__M*.txt (highest truncation of the preferred formulation)
and, if present, the exact-coefficient Li-factorised RCWA files conv__<case>__li_analytic__M*.txt.
Returns a vector of (Dict (ib,pol,m,n) => (rs,rp), header, incidence names, file), FMMAX entries first.
"""
function load_ref(case; prefer = ("fft", "pol", "jones_direct", "jones"))
    isdir(REFS) || return nothing
    fs = readdir(REFS)
    tr(f) = parse(Int, match(r"__[MRC](\d+)\.txt$", f).captures[1])
    out = []
    for form in prefer
        c = filter(f -> startswith(f, case * "__" * form * "__") && occursin(r"__[MRC]\d+\.txt$", f), fs)
        isempty(c) && continue
        sort!(c; by = tr)
        for f in c[max(1, end - 1):end]
            push!(out, (read_ref(joinpath(REFS, f), case)..., f))
        end
        break
    end
    c = filter(f -> startswith(f, "conv__" * case * "__") && occursin(r"__[MRC]\d+\.txt$", f), fs)
    sort!(c; by = tr)
    for f in c[max(1, end - 1):end]
        push!(out, (read_ref(joinpath(REFS, f), case)..., f))
    end
    isempty(out) ? nothing : out
end
function read_ref(path, case)
    c = spec["cases"][case]; Lx = c["Lx"]; Ly = c["Ly"]; oned = c["dim"] == 1
    hdr = ""; incs = String[]
    out = Dict{NTuple{4, Int}, NTuple{2, ComplexF64}}()
    for ln in eachline(path)
        if startswith(ln, "# case")
            hdr = ln; incs = split(split(ln, "incidences=")[2])
        end
        startswith(ln, "#") && continue
        f = split(ln); length(f) < 10 && continue
        ib, pol, m, n = parse.(Int, f[1:4]); v = parse.(Float64, f[5:8])
        sx, sy = spec_sines(spec, String(incs[ib]))[1][1]
        kx = k0 * sx + 2π * m / Lx; ky = k0 * sy + (oned ? 0.0 : 2π * n / Ly)
        k0^2 - kx^2 - ky^2 > 0 || continue
        out[(ib, pol, m, n)] = rsp_from_Et(complex(v[1], v[2]), complex(v[3], v[4]), kx, ky, k0)
    end
    out, hdr, String.(incs)
end

"Compare FDTD orders with a reference: returns per (inc,pol) max relative efficiency error and phase error."
function compare(fd, ref, ninc; ethr = 1e-3)
    rows = []
    for ib in 1:ninc, pol in 1:2
        e_rel = 0.0; ph = 0.0; e_abs = 0.0; e0 = NaN; p0 = NaN
        for ((jb, jp, m, n), r) in ref
            (jb == ib && jp == pol) || continue
            haskey(fd, (ib, pol, m, n)) || continue
            f = fd[(ib, pol, m, n)]
            η(v) = abs2(v[1]) + abs2(v[2])
            ηr = η(r); ηf = η(f)
            # efficiency includes Re kz/kz0, identical for both -> relative error unaffected
            co = pol == 1 ? 1 : 2       # co-polarised component
            if ηr > ethr
                e_rel = max(e_rel, abs(ηf - ηr) / ηr)
                abs(r[co]) > 1e-2 && (ph = max(ph, abs(angle(f[co] / r[co]))))
            end
            e_abs = max(e_abs, sqrt(abs2(f[1] - r[1]) + abs2(f[2] - r[2])))
            if m == 0 && n == 0
                e0 = abs(ηf - ηr) / ηr; p0 = abs(angle(f[co] / r[co]))
            end
        end
        push!(rows, (ib = ib, pol = pol, erel = e_rel, ph = ph, eabs = e_abs, e0 = e0, p0 = p0))
    end
    rows
end

# ---------------------------------------------------------------- sections
function sec_tmm()
    say("== planar stacks vs analytic TMM (r_s, r_p of the zeroth order at z = h) ==")
    say("   open frame: absorber layer = vacuum; full: absorber layer = TaBN.  Lx = 4 nm (nx = Lx/h).")
    say("   err = max over 4 incidences {6deg s, 6deg p, conical (6deg, phi=30) s, normal p} of |r_fdtd - r_tmm|")
    incs = [Incidence(6.0, 0.0, 1, 0), Incidence(6.0, 0.0, 0, 1), Incidence(6.0, 30.0, 1, 0), Incidence(0.0, 0.0, 0, 1)]
    for (bg, nm) in ((1.0 + 0im, "open"), (EUVFDTD.N_TaBN^2, "full"))
        prob = euv_problem(Lx = 4.0, absorber_bg = bg)
        refs = [stack_reflection(prob, inc) for inc in incs]
        say(@sprintf("  %s: |r_s(6deg)| = %.6f  arg = %.6f", nm, abs(refs[1].rs), angle(refs[1].rs)))
        for T in (Float64, Float32), sch in (:yee2, :compact4), zs in (0.0, 0.5), h in (1.0, 0.5, 0.25, 0.125)
            (T == Float32 && zs != 0.0) && continue
            (sch == :yee2 && h == 0.125) && continue
            prob.Lx / h == round(prob.Lx / h) || continue
            local res, st
            t = @elapsed (res, st) = solve_euv(backend, T, prob, incs; h = h, scheme = sch, zshift = zs,
                                               tol = T == Float32 ? 3e-7 : 1e-9, maxper = 300)
            errs = [(r = res[(j, 0, 0)]; max(abs(r[1] - refs[j].rs), abs(r[2] - refs[j].rp))) for j in 1:4]
            say(@sprintf("  %-5s %-7s %-8s zshift=%.1f h=%.3f  nz=%4d periods=%5.1f t=%6.2fs  err: %s", nm, T, sch, zs, h,
                         st.nz, st.info[:periods], t, join([@sprintf("%.2e", e) for e in errs], " ")))
        end
    end
end

function sec_ls()
    cases = length(ARGS) >= 2 ? split(ARGS[2], ",") : ["ls64_11"]
    hs = length(ARGS) >= 3 ? parse.(Float64, split(ARGS[3], ",")) : [1.0, 0.5, 0.25]
    sch = length(ARGS) >= 4 ? Symbol(ARGS[4]) : :compact4
    T = (length(ARGS) >= 5 && ARGS[5] == "f64") ? Float64 : Float32
    incset = length(ARGS) >= 6 ? ARGS[6] : "acc"
    sines, names = spec_sines(spec, incset)
    incs = Incidence[]
    for (sx, sy) in sines, pol in 1:2
        push!(incs, inc_s(sx, sy, pol == 1 ? 1 : 0, pol == 2 ? 1 : 0))
    end
    say("== 1D line/space masks vs FMMAX ==   scheme = $sch  T = $T  incidences = $incset ($(join(names, " "))) x (s, p)")
    say("   errors: erel = max over propagating orders with eta > 1e-3 of |eta_fdtd - eta_ref|/eta_ref;")
    say("           ph = max |arg(r_co,fdtd / r_co,ref)| (rad) over those orders (|r_co| > 0.01); 0 = zeroth order only")
    for case in cases
        prob = spec_problem(spec, String(case))
        refs = incset == "acc" ? load_ref(String(case)) : nothing
        refs === nothing && say("  (no FMMAX reference for $case in $REFS)")
        if refs !== nothing
            for (r, hdr, incn, f) in refs
                say("  ref: ", f, "   ", length(r), " propagating (inc,pol,order) entries")
            end
        end
        results = []
        for h in hs
            local res, st
            t = @elapsed (res, st) = solve_euv(backend, T, prob, incs; h = h, scheme = sch, tol = T == Float32 ? 3e-7 : 1e-9,
                                               maxper = 400)
            # map batch j -> (ib, pol)
            fd = Dict{NTuple{4, Int}, NTuple{2, ComplexF64}}()
            for ((b, m, n), v) in res
                fd[((b - 1) ÷ 2 + 1, (b - 1) % 2 + 1, m, n)] = v
            end
            push!(results, (h = h, fd = fd, st = st, t = t))
            say(@sprintf("  %s %s h=%.4f grid %dx%dx%d  periods=%.0f  steps=%d  wall=%.2fs (%.3fs per incidence-polarisation)",
                         case, sch, h, st.nx, st.ny, st.nz, st.info[:periods], st.info[:steps], t, t / length(incs)))
            if refs !== nothing
                for (ri, rr) in enumerate(refs)
                    (ri == length(refs) || ri % 2 == 0) || continue      # highest truncation of each family
                    rows = compare(fd, rr[1], length(names))
                    say(@sprintf("     vs %-40s MAX erel=%.2e ph=%.2e max|dr|=%.2e", rr[4], maximum(r.erel for r in rows),
                                 maximum(r.ph for r in rows), maximum(r.eabs for r in rows)))
                end
                ref = refs[end][1]
                rows = compare(fd, ref, length(names))
                for rw in rows
                    say(@sprintf("     %-6s %s  erel=%.2e ph=%.2e | zeroth: erel=%.2e ph=%.2e | max|dr|=%.2e", names[rw.ib],
                                 rw.pol == 1 ? "s" : "p", rw.erel, rw.ph, rw.e0, rw.p0, rw.eabs))
                end
                say(@sprintf("     MAX  erel=%.2e  ph=%.2e  max|dr|=%.2e", maximum(r.erel for r in rows), maximum(r.ph for r in rows),
                             maximum(r.eabs for r in rows)))
            end
        end
        # Richardson extrapolation of the two finest grids (assumed order p = 2, interface-limited)
        if length(results) >= 2 && refs !== nothing
            a = results[end-1]; b = results[end]; ρ = a.h / b.h
            for p in (2, 3, 4)
                fx = Dict(k => ((ρ^p .* b.fd[k] .- a.fd[k]) ./ (ρ^p - 1)) for k in keys(b.fd) if haskey(a.fd, k))
                fx = Dict(k => (v[1], v[2]) for (k, v) in fx)
                rows = compare(fx, refs[end][1], length(names))
                say(@sprintf("  Richardson p=%d (h=%.3f,%.3f): MAX erel=%.2e ph=%.2e max|dr|=%.2e", p, a.h, b.h,
                             maximum(r.erel for r in rows), maximum(r.ph for r in rows), maximum(r.eabs for r in rows)))
            end
            # observed order from three grids
            if length(results) >= 3
                c = results[end-2]
                ks = [k for k in keys(b.fd) if haskey(a.fd, k) && haskey(c.fd, k)]
                d1 = maximum(abs(c.fd[k][1] - a.fd[k][1]) + abs(c.fd[k][2] - a.fd[k][2]) for k in ks)
                d2 = maximum(abs(a.fd[k][1] - b.fd[k][1]) + abs(a.fd[k][2] - b.fd[k][2]) for k in ks)
                say(@sprintf("  observed order from h=%.3f,%.3f,%.3f self-differences: %.2f", c.h, a.h, b.h, log(d1 / d2) / log(c.h / a.h)))
            end
        end
        # reference self-convergence
        if refs !== nothing && length(refs) >= 2
            r1 = refs[end-1][1]; r2 = refs[end][1]
            d = maximum(sqrt(abs2(r1[k][1] - r2[k][1]) + abs2(r1[k][2] - r2[k][2])) for k in keys(r2) if haskey(r1, k))
            say(@sprintf("  FMMAX self-difference %s vs %s: max|dr| = %.2e", refs[end-1][4], refs[end][4], d))
        end
    end
end

function sec_ls3d()
    case = get(ARGS, 2, "ch128")
    hs = length(ARGS) >= 3 ? parse.(Float64, split(ARGS[3], ",")) : [1.0, 0.5]
    T = (length(ARGS) >= 4 && ARGS[4] == "f64") ? Float64 : Float32
    want = length(ARGS) >= 5 ? split(ARGS[5], ",") : nothing
    prob = spec_problem(spec, case)
    refs = load_ref(case)
    names = refs[end][3]
    say("== 3D (2D-periodic) mask $case vs RCWA ==  compact4  T = $T  (one run per incidence and polarisation)")
    for (r, hdr, incn, f) in refs
        say("  ref: ", f, "   ", length(r), " propagating entries;  incidences ", join(incn, " "))
    end
    results = []
    for h in hs
        fd = Dict{NTuple{4, Int}, NTuple{2, ComplexF64}}(); tt = 0.0; nrun = 0; local st
        for (ib, nm) in enumerate(names)
            (want === nothing || nm in want) || continue
            sx, sy = spec_sines(spec, nm)[1][1]
            for pol in 1:2
                inc = inc_s(sx, sy, pol == 1 ? 1 : 0, pol == 2 ? 1 : 0)
                t = @elapsed (res, st) = solve_euv(backend, T, prob, [inc]; h = h, scheme = :compact4,
                                                   tol = T == Float32 ? 3e-7 : 1e-9, maxper = 200)
                tt += t; nrun += 1
                for ((b, m, n), v) in res
                    fd[(ib, pol, m, n)] = v
                end
                say(@sprintf("  %s h=%.3f %-6s %s grid %dx%dx%d periods=%.0f steps=%d wall=%.1fs", case, h, nm, pol == 1 ? "s" : "p",
                             st.nx, st.ny, st.nz, st.info[:periods], st.info[:steps], t))
            end
        end
        push!(results, (h = h, fd = fd))
        for rr in refs
            rows = filter(r -> !isnan(r.e0), compare(fd, rr[1], length(names)))
            say(@sprintf("     h=%.3f vs %-36s MAX erel=%.2e ph=%.2e max|dr|=%.2e  zeroth erel=%.2e ph=%.2e", h, rr[4],
                         maximum(r.erel for r in rows), maximum(r.ph for r in rows), maximum(r.eabs for r in rows),
                         maximum(r.e0 for r in rows), maximum(r.p0 for r in rows)))
        end
        say(@sprintf("     time per incidence-polarisation: %.1f s", tt / nrun))
    end
    if length(results) >= 2
        a = results[end-1]; b = results[end]; ρ = a.h / b.h
        fx = Dict(k => Tuple((ρ^2 .* collect(b.fd[k]) .- collect(a.fd[k])) ./ (ρ^2 - 1)) for k in keys(b.fd) if haskey(a.fd, k))
        for rr in refs
            rows = filter(r -> !isnan(r.e0), compare(fx, rr[1], length(names)))
            say(@sprintf("     Richardson p=2 vs %-30s MAX erel=%.2e ph=%.2e max|dr|=%.2e", rr[4], maximum(r.erel for r in rows),
                         maximum(r.ph for r in rows), maximum(r.eabs for r in rows)))
        end
    end
    r1 = refs[1][1]; r2 = refs[end][1]
    d = maximum(sqrt(abs2(r1[k][1] - r2[k][1]) + abs2(r1[k][2] - r2[k][2])) for k in keys(r2) if haskey(r1, k))
    say(@sprintf("  reference spread %s vs %s: max|dr| = %.2e", refs[1][4], refs[end][4], d))
end

if SECTION == "tmm"
    section(sec_tmm, "tmm")
elseif SECTION == "ls"
    section(sec_ls, "ls_" * replace(get(ARGS, 2, "ls64_11"), "," => "_") * "_" * get(ARGS, 4, "compact4"))
elseif SECTION == "ls3d"
    section(sec_ls3d, "ls3d_" * get(ARGS, 2, "ch128"))
elseif SECTION == "summary"
    open(joinpath(OUT, "summary.txt"), "w") do io
        for f in sort(readdir(OUT))
            (endswith(f, ".txt") && f != "summary.txt") || continue
            println(io, read(joinpath(OUT, f), String))
        end
    end
end
