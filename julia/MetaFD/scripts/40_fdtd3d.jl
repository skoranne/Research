# Verification of the 3D nonlinear dispersive Maxwell FDTD (src/fdtd3d.jl).
#   julia --project=. scripts/40_fdtd3d.jl SECTION [cpu]
# SECTION: kerr | conv | energy | cfl | shg1d | shg3d | perf | cpuperf | summary | all
# Each section writes results/fdtd3d/<section>.txt (+ plots); `summary` concatenates them into summary.txt.
# GPU sections are short (< few minutes) so they can be serialised through the shared GPU lock.
ENV["GKSwstype"] = "100"
using MetaFD, KernelAbstractions, CUDA, LinearAlgebra, Printf, Random, Plots, Statistics, FFTW, DelimitedFiles
include(joinpath(@__DIR__, "..", "src", "fdtd3d.jl"))
const OUT = joinpath(@__DIR__, "..", "results", "fdtd3d"); mkpath(OUT)
const SECTION = isempty(ARGS) ? "all" : ARGS[1]
const FORCECPU = "cpu" in ARGS
gpu = CUDA.functional() && !FORCECPU
backend = gpu ? CUDABackend() : CPU()
rate(e) = [log2(e[i] / e[i+1]) for i in 1:length(e)-1]
ratesN(e, N) = [log(e[i] / e[i+1]) / log(N[i+1] / N[i]) for i in 1:length(e)-1]
fmt(v; f = "%.3e") = join(map(x -> Printf.format(Printf.Format(f), x), v), " ")
logf = Ref{IOStream}()
say(a...) = (s = string(a...); println(s); println(logf[], s); flush(logf[]))
function section(f, name)
    logf[] = open(joinpath(OUT, "$name.txt"), "w")
    say("backend: ", backend, gpu ? " ($(CUDA.name(CUDA.device())))" : " (CPU, $(Threads.nthreads()) threads)")
    t = @elapsed f()
    say(@sprintf("[%s done in %.1f s]", name, t)); close(logf[])
end
hostE(st, a) = Array(st.E[a])

# ============================================================ 0. vector energy-Kerr law
function sec_kerr()
    say("== vector discrete-gradient Kerr law ==")
    say("  dD = chi3 (|a|^2 a - |b|^2 b) + (chi3/2)|a-b|^2 (a-b),  a = E^{n+1}, b = E^n (node values)")
    say("  claim: ((a+b)/2).dD = (3/4) chi3 (|a|^4 - |b|^4);   dD - [D(a)-D(b)] = (chi3/2)|a-b|^2(a-b) = O(dt^3)")
    # exact polynomial identity check (expand both sides as polynomials with rational coefficients)
    try
        @eval using Symbolics
        @eval begin
            @variables a1 a2 a3 b1 b2 b3 χ
            av = [a1, a2, a3]; bv = [b1, b2, b3]
            sa = sum(av .^ 2); sb = sum(bv .^ 2); dv = av .- bv
            dD = χ .* (sa .* av .- sb .* bv) .+ (χ / 2) * sum(dv .^ 2) .* dv
            lhs = sum((av .+ bv) ./ 2 .* dD); rhs = 3χ / 4 * (sa^2 - sb^2)
            resid = Symbolics.simplify(Symbolics.expand(lhs - rhs))
            say("  Symbolics: expand(Ebar.dD - 3/4 chi3 (|a|^4-|b|^4)) = ", resid)
            # 1D reduction
            r1 = Symbolics.simplify(Symbolics.expand(substitute(dD[1], Dict(a2 => 0, a3 => 0, b2 => 0, b3 => 0)) -
                                                     3χ / 2 * (a1^2 + b1^2) * (a1 - b1)))
            say("  1D reduction vs (3/2)chi3(a^2+b^2)(a-b) of nlmaxwell1d: difference = ", r1)
            # incremental tangent consistency: d/dε dD(b + ε v, b) at ε=0 = chi3(|b|^2 v + 2 (b.v) b)
            @variables v1 v2 v3 ε
            vv = [v1, v2, v3]; ae = bv .+ ε .* vv
            dDe = χ .* (sum(ae .^ 2) .* ae .- sb .* bv) .+ (χ / 2) * sum((ε .* vv) .^ 2) .* (ε .* vv)
            tang = [Symbolics.expand(substitute(Symbolics.derivative(dDe[i], ε), Dict(ε => 0))) for i in 1:3]
            ex = [Symbolics.expand(χ * (sb * vv[i] + 2 * sum(bv .* vv) * bv[i])) for i in 1:3]
            say("  tangent - chi3(|E|^2 I + 2 E E^T) v = ", Symbolics.simplify.(tang .- ex))
        end
    catch err
        say("  (Symbolics check unavailable: ", sprint(showerror, err)[1:min(end, 200)], ")")
    end
    Random.seed!(1); mx = 0.0; mxn = 0.0
    for _ in 1:10^5
        a = randn(3) .* exp(randn()); b = randn(3) .* exp(randn()); χ = rand()
        dD = χ * (dot(a, a) * a - dot(b, b) * b) + χ / 2 * dot(a - b, a - b) * (a - b)
        e = dot((a + b) / 2, dD) - 0.75χ * (dot(a, a)^2 - dot(b, b)^2)
        mx = max(mx, abs(e) / (χ * (dot(a, a)^2 + dot(b, b)^2))); mxn = max(mxn, abs(e))
    end
    say(@sprintf("  random check (1e5 pairs, Float64): max rel. defect %.2e", mx))
    # the naive extension (3/2)chi3(|a|^2+|b|^2)(a-b) is energy-exact but INCONSISTENT for rotating fields
    b = [1.0, 0, 0]; v = [0, 1.0, 0]; ε = 1e-6; a = b + ε * v
    naive = 1.5 * (dot(a, a) + dot(b, b)) * (a - b) / ε
    ours = ((dot(a, a) * a - dot(b, b) * b) + 0.5dot(a - b, a - b) * (a - b)) / ε
    say(@sprintf("  rotation test b=e_x, a=b+eps e_y: dD/eps naive = %.4f e_y, ours = %.4f e_y, exact tangent |E|^2 = 1", naive[2], ours[2]))
    say("  chi2 (3m, LiNbO3): P = grad Psi, Psi = c31(ax^2+ay^2)az + c33 az^3/3 - c22 ax^2 ay + c22 ay^3/3, energy 2 Psi")
    say("     (pointwise in time: O(dt^2) energy defect, as in 1D; see energy section)")
end

# ============================================================ 1. convergence
function plane_wave(backend, T, key, N; ws = nothing, Tend = 0.5, courant = 0.25)
    L = 1.0; h = L / N; k = 2π .* (1.0, 2.0, 1.0); ω = norm(k)
    E0 = (1.0, 0.0, -1.0); kh = k ./ ω
    H0 = (kh[2] * E0[3] - kh[3] * E0[2], kh[3] * E0[1] - kh[1] * E0[3], kh[1] * E0[2] - kh[2] * E0[1])
    st = FDTD3D(backend, T, (N, N, N), h; scheme = key, courant = courant)
    ns = ceil(Int, Tend / st.dt); dt = Tend / ns; st.dt = T(dt)
    tH = ws === nothing ? -dt / 2 : 0.0
    ph(x, y, z) = k[1] * x + k[2] * y + k[3] * z
    set_fields!(st, (a, x, y, z) -> E0[a] * sin(ph(x, y, z)), (a, x, y, z) -> H0[a] * sin(ph(x, y, z) - ω * tH))
    for n in 1:ns
        ws === nothing ? step!(st) : step_composed!(st, ws, dt)
    end
    err = 0.0; nrm = 0.0
    for a in 1:3
        E = hostE(st, a)
        for i in 1:N, j in 1:N, l in 1:N
            x = coordsE(st, a, i, j, l)
            err += (E[i, j, l] - E0[a] * sin(ph(x...) - ω * Tend))^2; nrm += (E0[a] * sin(ph(x...) - ω * Tend))^2
        end
    end
    sqrt(err / nrm), ns
end
function sec_conv()
    Ns = [16, 24, 32, 48]
    say("== 1. convergence: periodic unit box, plane wave k = 2pi(1,2,1), E0 = (1,0,-1), t = 0.5 (1.23 periods), Float64 ==")
    say("   relative L2 error of E at t_end; Courant c dt/h = 0.25 (all schemes)")
    p = plot(; xscale = :log10, yscale = :log10, xlabel = "N", ylabel = "rel. L2 error", legend = :bottomleft,
             title = "3D plane wave, periodic box")
    rows = []
    for (tname, ws) in (("leapfrog", nothing), ("Yoshida4", YOSHIDA4), ("Yoshida6", YOSHIDA6)), key in (:yee2, :compact4)
        errs = Float64[]
        for N in Ns
            e, ns = plane_wave(backend, Float64, key, N; ws = ws); push!(errs, e)
        end
        r = ratesN(errs, Ns)
        say(@sprintf("  %-9s %-9s errors %s  orders %s", key, tname, fmt(errs), fmt(r; f = "%.2f")))
        plot!(p, Ns, errs; marker = :o, label = "$key/$tname", ls = ws === nothing ? :dash : :solid)
        push!(rows, (key, tname, errs, r))
    end
    plot!(p, Ns, 0.5 .* (16 ./ Ns) .^ 2; ls = :dot, color = :black, label = "N^-2")
    plot!(p, Ns, 0.01 .* (16 ./ Ns) .^ 4; ls = :dashdot, color = :black, label = "N^-4")
    savefig(p, joinpath(OUT, "convergence.png"))
    # CPU cross-check of the GPU result at one size
    if gpu
        e_g, _ = plane_wave(backend, Float64, :compact4, 16; ws = YOSHIDA4)
        e_c, _ = plane_wave(CPU(), Float64, :compact4, 16; ws = YOSHIDA4)
        say(@sprintf("  GPU vs CPU (compact4/Yoshida4, N=16): errors %.12e vs %.12e (diff %.1e)", e_g, e_c, abs(e_g - e_c)))
    end
end

# ============================================================ 2. discrete energy
function energy_run(; N = 24, nsteps = 10_000, δ = 0.0, kerr = :energy, chi3 = 0.05, chi2 = (0.0, 0.0, 0.0),
                    debye = false, courant = 0.4, every = 1, interp = :int4, amp = 1.0)
    h = 1.0 / N
    m = Material(eps_inf = 2.0, poles = [lorentz(1.5, 8.0, δ), lorentz(0.5, 20.0, δ)],
                 debye = debye ? [MetaFD.Debye(1.0, 0.05)] : MetaFD.Debye[])
    st = FDTD3D(backend, Float64, (N, N, N), h; scheme = :compact4, mats = (m, m, m), chi3 = chi3, chi2 = chi2,
                kerr = kerr, courant = courant, interp = interp)
    f(a, x, y, z) = amp * (a == 1 ? sin(2π * y) + 0.3cos(4π * z) + 0.2sin(2π * (x + z)) :
                           a == 2 ? 0.8cos(2π * z) + 0.2sin(2π * x) + 0.1cos(6π * x) :
                           0.7sin(2π * x) + 0.4cos(2π * (x + y)))
    Random.seed!(3)
    set_fields!(st, f, (a, x, y, z) -> 0.3f(mod1(a + 1, 3), z, x, y))
    # add a little random (non-smooth) content so that every wavenumber is excited
    for a in 1:3
        copyto!(st.E[a], Array(st.E[a]) .+ 0.05amp .* randn(N, N, N))
    end
    Hold = ntuple(a -> similar(st.H[a]), 3)
    W = Float64[]; tt = Float64[]
    for n in 1:nsteps
        if n % every == 0 || n == 1
            push!(W, step_energy!(st, Hold)); push!(tt, st.t)
        else
            step!(st)
        end
    end
    (W = W, t = tt, st = st)
end
function sec_energy()
    say("== 2. discrete energy, periodic 24^3 box, compact4, Float64, LiNbO3-like 2-pole Lorentz (eps_inf=2, de=1.5,0.5,")
    say("   w0=8,20), chi3 = 0.05, smooth + 5% random initial E, |E|max ~ 1.3 => chi3|E|^2 up to ~0.08 ==")
    nst = 10_000
    p = plot(; xlabel = "t", ylabel = "(W - W0)/W0", title = "3D discrete energy (compact4)", legend = :bottomleft)
    cases = [("lossless Lorentz + Kerr(energy law)", (;)),
             ("lossless Lorentz + Kerr(pointwise)", (; kerr = :pointwise)),
             ("lossless + Kerr(energy), avg2 interp", (; interp = :avg2)),
             ("Lorentz damped b1=0.5 + Kerr(energy)", (; δ = 0.5)),
             ("lossless Lorentz + Debye(de=1,tau=0.05) + Kerr", (; debye = true))]
    for (name, kw) in cases
        r = energy_run(; nsteps = nst, kw...)
        W = r.W; rel = (W .- W[1]) ./ W[1]
        mono = all(diff(W) .<= 1e-13 * W[1])
        say(@sprintf("  %-46s steps %d  max|W-W0|/W0 = %.3e  final %.3e  monotone non-increasing: %s  Jacobi iters/step %.1f  max res %.1e",
                     name, nst, maximum(abs.(rel)), rel[end], mono, r.st.iters / r.st.solves, r.st.maxres))
        plot!(p, r.t, rel .+ (maximum(abs.(rel)) < 1e-10 ? 0.0 : 0.0); label = name)
    end
    savefig(p, joinpath(OUT, "energy.png"))
    # round-off growth of the conserved case: log-scale plot of |W-W0|/W0
    r = energy_run(; nsteps = nst)
    p2 = plot(r.t[2:end], abs.(r.W[2:end] .- r.W[1]) ./ r.W[1] .+ 1e-18; yscale = :log10, xlabel = "t",
              ylabel = "|W-W0|/W0", label = "Lorentz + Kerr(energy)", title = "energy drift, lossless (round-off)")
    rp = energy_run(; nsteps = nst, kerr = :pointwise)
    plot!(p2, rp.t[2:end], abs.(rp.W[2:end] .- rp.W[1]) ./ rp.W[1] .+ 1e-18; label = "Kerr pointwise")
    savefig(p2, joinpath(OUT, "energy_drift_log.png"))
    # chi2: energy defect O(dt^2) (pointwise chi2 law) -- halve dt twice over a fixed time
    say("  chi2 (LiNbO3 3m tensor, c31,c22,c33 = 0.02,0.01,0.05), no chi3: max |W-W0|/W0 over t = 4 vs Courant")
    ds = Float64[]
    for S in (0.4, 0.2, 0.1)
        st0 = FDTD3D(backend, Float64, (24, 24, 24), 1 / 24; courant = S)
        ns = round(Int, 4.0 / Float64(st0.dt))
        rr = energy_run(; nsteps = ns, chi3 = 0.0, chi2 = (0.02, 0.01, 0.05), courant = S, every = 4)
        push!(ds, maximum(abs.(rr.W .- rr.W[1])) / rr.W[1])
        say(@sprintf("     Courant %.2f  steps %5d  max rel. defect %.3e", S, ns, ds[end]))
    end
    say("     observed order in dt: ", fmt(rate(ds); f = "%.2f"), "  (expected 2)")
end

# ============================================================ 3. CFL
function grows(key, S; N = 16, nsteps = 3000)
    st = FDTD3D(backend, Float64, (N, N, N), 1.0 / N; scheme = key, courant = S)
    Random.seed!(7)
    for a in 1:3
        copyto!(st.E[a], randn(N, N, N)); copyto!(st.H[a], randn(N, N, N))
    end
    m0 = maximum(maximum(abs, st.E[a]) for a in 1:3)
    for n in 1:nsteps
        step!(st)
    end
    m1 = maximum(maximum(abs, st.E[a]) for a in 1:3)
    !(m1 < 1e3 * m0)
end
function sec_cfl()
    say("== 3. measured CFL limit: random E, H on a periodic 16^3 box (Nyquist mode present), Float64, 3000 steps,")
    say("   'unstable' = max|E| grows by > 1e3; bisection to 1e-6 ==")
    for key in (:yee2, :exp4, :compact4, :compact6)
        s = STAGGERED[key]; ρ = stability_rho(s); Sth = 1 / (sqrt(3) * ρ)
        lo = 0.98Sth; hi = 1.02Sth
        @assert !grows(key, lo) && grows(key, hi)
        while (hi - lo) > 1e-6 * Sth
            mid = (lo + hi) / 2
            grows(key, mid) ? (hi = mid) : (lo = mid)
        end
        say(@sprintf("  %-9s rho = %.6f  theory 1/(sqrt3 rho) = %.6f   measured S_max in [%.6f, %.6f]  (rel. %.1e)",
                     key, ρ, Sth, lo, hi, (lo + hi) / 2 / Sth - 1))
    end
end

# ============================================================ 4a. SHG: quasi-1D 3D run vs 1D solver vs coupled-mode theory
"Discrete refractive index of the scheme (leapfrog + CN ADE + staggered operator) at angular frequency w."
function n_discrete(m::Material, ω, h, dt, s)
    ωl = 2 / dt * sin(ω * dt / 2); ωc = 2 / dt * tan(ω * dt / 2)
    εd = m.eps_inf + sum(p.a0 / (p.b0 - ωc^2) for p in m.poles)
    target = ωl * sqrt(εd) * h
    lo, hi = 0.0, π
    for _ in 1:200
        mid = (lo + hi) / 2
        MetaFD.modified_wavenumber(s, mid) < target ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2 / h / ω
end
function sec_shg1d()
    u = Units(); λ = 1.064; f = 1 / λ; ω = 2π * f
    mLN = lithium_niobate(:e); mo = lithium_niobate(:o)
    c33 = chi2_norm(u, 25.0); c31 = chi2_norm(u, 4.4); c22 = chi2_norm(u, 2.1)
    mE = Material(name = "LN-e", eps_inf = mLN.eps_inf, poles = mLN.poles, chi2 = c33, chi3 = 0.0)
    mO = Material(name = "LN-o", eps_inf = mo.eps_inf, poles = mo.poles)
    h = 0.02; nx = 700; npml = 40; ntr = 4; isrc = 60
    S = 0.25; dt = S * h
    E0 = 0.1                       # normalised (1e8 V/m)
    say("== 4a. SHG, 1064 nm, LiNbO3 e-wave (E || optic axis z, d33 = 25 pm/V -> c33 = $(c33)), propagation along x ==")
    say(@sprintf("   3D grid %d x %d x %d (y,z periodic, CPML %d along x), h = %.3f um, dt = %.4f, compact4, CW source E0=%.2f", nx, ntr, ntr, npml, h, dt, E0))
    n1 = sellmeier_LN(λ, :e); n2 = sellmeier_LN(λ / 2, :e)
    Lc = λ / (4 * (n2 - n1))
    n1d = n_discrete(mE, ω, h, dt, STAGGERED[:compact4]); n2d = n_discrete(mE, 2ω, h, dt, STAGGERED[:compact4])
    Lcd = λ / (4 * (n2d - n1d))
    say(@sprintf("   Sellmeier n_e(1064) = %.5f, n_e(532) = %.5f, coherence length Lc = %.4f um", n1, n2, Lc))
    say(@sprintf("   discrete-scheme indices %.5f, %.5f -> Lc(discrete) = %.4f um", n1d, n2d, Lcd))
    ramp = 10 / f
    src(t) = E0 * 0.5 * (1 + tanh(2 * (t - 1.5ramp) / ramp)) * sin(ω * t)
    # current amplitude for a soft D source giving ~E0 travelling waves: J = 2 n E0 ... (scale by 2 n1 * omega / k ~ 2 n1)
    Jamp = 2 * n1 / h
    Tw = 20 / f; tstart = 60.0; tend = tstart + Tw
    nsteps = round(Int, tend / dt)
    # ---- 3D (quasi-1D)
    st = FDTD3D(backend, Float64, (nx, ntr, ntr), h; scheme = :compact4, periodic = (false, true, true),
                npml = (npml, 0, 0), dt = dt, mats = (mO, mO, mE), chi2 = (c31, c22, c33), interp = :int4)
    prof = KernelAbstractions.ones(backend, Float64, ntr, ntr)
    # ---- 1D reference
    s1 = NLMaxwell1D(nx, h, [mE], ones(Int, nx); scheme = :compact4, periodic = false, npml = npml, dt = dt)
    A1 = zeros(ComplexF64, nx); A2 = zeros(ComplexF64, nx); B1 = zeros(ComplexF64, nx); B2 = zeros(ComplexF64, nx)
    maxdiff = 0.0; maxE = 0.0
    for n in 1:nsteps
        t = st.t; amp = Jamp * src(t)
        step!(st; src = (3, 1, isrc, prof, amp))
        step!(s1; src = (isrc, amp))
        e3 = Array(view(st.E[3], :, 1, 1))
        if n % 10 == 0
            maxdiff = max(maxdiff, maximum(abs.(e3 .- s1.E))); maxE = max(maxE, maximum(abs, s1.E))
        end
        if st.t >= tstart && st.t <= tend
            # Hann-weighted DFT (kills leakage of the omega line into the 2 omega bin)
            w = dt * 2 / Tw * 2 * sin(π * (st.t - tstart) / Tw)^2
            A1 .+= w .* e3 .* cis(ω * st.t); A2 .+= w .* e3 .* cis(2ω * st.t)
            B1 .+= w .* s1.E .* cis(ω * st.t); B2 .+= w .* s1.E .* cis(2ω * st.t)
        end
    end
    ex = maximum(abs, Array(st.E[1])); ey = maximum(abs, Array(st.E[2]))
    say(@sprintf("   3D vs 1D solver (same scheme): max |Ez_3D - E_1D| = %.2e (max |E| = %.3f, rel %.1e); max|Ex|,|Ey| = %.1e, %.1e",
                 maxdiff, maxE, maxdiff / maxE, ex, ey))
    say(@sprintf("   3D Jacobi iterations per step %.1f, max residual %.1e", st.iters / st.solves, st.maxres))
    x = ((1:nx) .- isrc) .* h
    rng = (isrc + 10):(nx - npml - 10)
    a1 = mean(abs.(A1[rng]))
    Δk = 2ω * (n1 - n2); Δkd = 2ω * (n1d - n2d)
    theory(xx, nn2, dk) = ω * c33 * a1^2 / nn2 * abs(sin(dk * xx / 2) / dk)
    th = theory.(x[rng], n2, Δk); thd = theory.(x[rng], n2d, Δkd)
    # least-squares fit |A2(x)| = C |sin(pi x / (2 Lc))| (grid search in Lc, C linear)
    xr = x[rng]; yr = abs.(A2[rng])
    best = (Inf, 0.0, 0.0)
    for L in range(0.8Lc, 1.2Lc; length = 4001)
        g = abs.(sin.(π .* xr ./ (2L))); C = dot(g, yr) / dot(g, g); r = sum(abs2, yr .- C .* g)
        r < best[1] && (best = (r, L, C))
    end
    Lfit = best[2]
    sel = rng[findall(xx -> 1.5Lc < xx < 2.5Lc, x[rng])]; xz = x[sel[argmin(abs.(A2[sel]))]]
    say(@sprintf("   fundamental |A1| = %.4f (spread %.1e);  peak |A2| = %.4e; first SH zero at x = %.3f um (= 2 Lc -> Lc = %.4f)",
                 a1, std(abs.(A1[rng])) / a1, maximum(abs.(A2[rng])), xz, xz / 2))
    say(@sprintf("   LSQ fit C|sin(pi x/2Lc)|: Lc = %.4f um, C = %.4e, rms misfit %.2e (rel. to C)", Lfit, best[3], sqrt(best[1] / length(xr)) / best[3]))
    say(@sprintf("   coherence length: simulated %.4f um, Sellmeier theory %.4f um (%.2f%%), discrete-dispersion theory %.4f um (%.2f%%)",
                 Lfit, Lc, 100 * (Lfit / Lc - 1), Lcd, 100 * (Lfit / Lcd - 1)))
    pk = best[3]; pth = ω * c33 * a1^2 / n2 / abs(Δk)
    # exact (non-SVEA) undepleted solution: E2 = C (e^{2ik1x} - e^{ik2x}), |C| = 2 w^2 c33 A1^2 / |k2^2 - 4k1^2|
    pex = 2 * 2 * ω^2 * c33 * a1^2 / abs((2ω * n2)^2 - 4 * (ω * n1)^2)
    pexd = 2 * 2 * ω^2 * c33 * a1^2 / abs((2ω * n2d)^2 - 4 * (ω * n1d)^2)
    say(@sprintf("   SH amplitude (fit C): simulated %.4e; SVEA w c33|A1|^2/(n2|dk|) = %.4e (ratio %.4f); exact 2-wave = %.4e (ratio %.4f); exact w/ discrete n = %.4e (ratio %.4f)",
                 pk, pth, pk / pth, pex, pk / pex, pexd, pk / pexd))
    say(@sprintf("   1D solver: peak |A2| = %.4e, max | |A2_3D| - |A2_1D| | = %.1e", maximum(abs.(B2[rng])), maximum(abs.(abs.(A2[rng]) .- abs.(B2[rng])))))
    p = plot(x[rng], abs.(A2[rng]); lw = 2, label = "3D FDTD |E(2w)|", xlabel = "x - x_src (um)", ylabel = "SH amplitude",
             title = "SHG in LiNbO3 (d33), 1064 -> 532 nm")
    plot!(p, x[rng], abs.(B2[rng]); ls = :dash, lw = 2, label = "1D solver")
    plot!(p, x[rng], th; ls = :dot, lw = 2, label = "SVEA, Sellmeier")
    plot!(p, x[rng], thd; ls = :dashdot, label = "SVEA, discrete dispersion")
    vline!(p, [Lc, 2Lc, 3Lc]; color = :gray, ls = :dot, label = "m Lc")
    savefig(p, joinpath(OUT, "shg_quasi1d.png"))
    writedlm(joinpath(OUT, "shg_quasi1d.csv"), hcat(x[rng], abs.(A1[rng]), abs.(A2[rng]), abs.(B2[rng]), th, thd), ',')
end

# ============================================================ 4b. SHG of a Gaussian beam-pulse in 3D (GPU, Float32)
function sec_shg3d()
    T = gpu ? Float32 : Float64
    u = Units(); λ = 1.064; f = 1 / λ; ω = 2π * f
    mE = lithium_niobate(:e); mO = lithium_niobate(:o)
    c33 = chi2_norm(u, 25.0); c31 = chi2_norm(u, 4.4); c22 = chi2_norm(u, 2.1)
    h = 0.03; npml = 20; nx = 320; ny = 96; nz = 96; isrc = npml + 6
    w0 = 0.8; E0 = 0.2; fwhm = 20.0
    say("== 4b. 3D Gaussian beam pulse, SHG in LiNbO3 (crystal frame, z = optic axis), E || z (d33), propagation +x ==")
    say(@sprintf("   grid %dx%dx%d (%.2f Mcells), h = %.3f um, CPML %d along x, y/z periodic, w0 = %.2f um, E0 = %.2f (%.1e V/m), %g fs FWHM, %s",
                 nx, ny, nz, nx * ny * nz / 1e6, h, npml, w0, E0, E0 * u.Eu, fwhm, T))
    st = FDTD3D(backend, T, (nx, ny, nz), h; scheme = :compact4, periodic = (false, true, true), npml = (npml, 0, 0),
                mats = (mO, mO, mE), chi2 = (c31, c22, c33), interp = :int4)
    say(@sprintf("   dt = %.5f (Courant %.3f, limit %.3f); %.2f GB device arrays", st.dt, st.dt / h, 1 / (sqrt(3) * 1.2),
                 (sizeof(eltype(st.E[1])) * nx * ny * nz * (14 + 2 * 9 + 8)) / 1e9))
    yc = (ny - 1) * h / 2; zc = (nz - 1) * h / 2
    prof = todev3(backend, T, [exp(-(((j - 1) * h - yc)^2 + ((k - 1 + 0.5) * h - zc)^2) / w0^2) for j in 1:ny, k in 1:nz])
    ls = LaserSource(u, LaserLine("1064", 1064.0); kind = :gauss, fwhm_fs = fwhm, n = 2.16)
    n1 = sellmeier_LN(λ, :e)
    Jamp = 2 * n1 / h * E0
    probes = [isrc + 20, isrc + 120, nx - npml - 10]
    jc = ny ÷ 2 + 1; kc = nz ÷ 2 + 1
    tend = ls.t0 + 3ls.T + (nx * h) * 2.4
    nsteps = round(Int, tend / Float64(st.dt))
    ser = zeros(nsteps, length(probes))
    # DFT accumulators on the x-z plane through the beam axis at w and 2w
    D1 = zeros(ComplexF64, nx, nz); D2 = zeros(ComplexF64, nx, nz)
    tk = @elapsed for n in 1:nsteps
        amp = Jamp * envelope(ls, st.t) * sin(ω * (st.t - ls.t0))
        step!(st; src = (3, 1, isrc, prof, amp))
        for (q, ip) in enumerate(probes)
            ser[n, q] = Float64(Array(view(st.E[3], ip:ip, jc, kc))[1])
        end
        if n % 4 == 0
            sl = Float64.(Array(view(st.E[3], :, jc, :)))
            D1 .+= sl .* cis(ω * st.t); D2 .+= sl .* cis(2ω * st.t)
        end
    end
    say(@sprintf("   %d steps in %.1f s (%.0f Mcell-steps/s incl. probes/DFT); Jacobi iters/step %.1f, max res %.1e",
                 nsteps, tk, nx * ny * nz * nsteps / tk / 1e6, st.iters / st.solves, st.maxres))
    # spectra at probes
    pl = plot(; yscale = :log10, xlabel = "f / f0", ylabel = "|E_z(f)|", title = "spectrum on the beam axis", xlims = (0, 3.5))
    for (q, ip) in enumerate(probes)
        s = ser[:, q] .* (0.5 .- 0.5cos.(2π .* (0:nsteps-1) ./ (nsteps - 1)))
        F = abs.(rfft(s)); fr = (0:length(F)-1) ./ (nsteps * Float64(st.dt)) ./ f
        i1 = argmin(abs.(fr .- 1)); i2 = argmin(abs.(fr .- 2))
        w1 = maximum(F[max(1, i1 - 5):i1+5]); w2 = maximum(F[max(1, i2 - 5):i2+5])
        say(@sprintf("   probe x = %5.2f um from source: |S(2f)|/|S(f)| = %.3e", (ip - isrc) * h, w2 / w1))
        plot!(pl, fr, F .+ 1e-12; label = @sprintf("x = %.1f um", (ip - isrc) * h))
    end
    savefig(pl, joinpath(OUT, "shg3d_spectrum.png"))
    xs = ((1:nx) .- isrc) .* h; zs = ((1:nz) .- 1) .* h .- zc
    p1 = heatmap(xs, zs, abs.(D1)'; xlabel = "x (um)", ylabel = "z (um)", title = "|E_z(w)| (x-z plane)", c = :viridis)
    p2 = heatmap(xs, zs, abs.(D2)'; xlabel = "x (um)", ylabel = "z (um)", title = "|E_z(2w)| (SH)", c = :inferno)
    savefig(plot(p1, p2; layout = (2, 1), size = (900, 700)), joinpath(OUT, "shg3d_fields.png"))
    ax2 = abs.(D2[:, kc]); ax1 = abs.(D1[:, kc])
    savefig(plot(xs, ax2 ./ maximum(ax1); xlabel = "x - x_src (um)", ylabel = "|E(2w)|/max|E(w)|", label = "on axis",
                 title = "SH build-up along the beam (pulse)"), joinpath(OUT, "shg3d_axis.png"))
end

# ============================================================ 5. throughput
function bench(backend, T, key, N; nonlinear = false, dispersive = nonlinear, nsteps = 40)
    mats = nothing; chi2 = (0.0, 0.0, 0.0)
    dispersive && (mats = (lithium_niobate(:o), lithium_niobate(:o), lithium_niobate(:e)))
    if nonlinear
        chi2 = (chi2_norm(Units(), 4.4), chi2_norm(Units(), 2.1), chi2_norm(Units(), 25.0))
    end
    st = FDTD3D(backend, T, (N, N, N), 1 / N; scheme = key, mats = mats, chi2 = chi2)
    Random.seed!(1)
    for a in 1:3; copyto!(st.E[a], T.(0.01 .* randn(N, N, N))); end
    for _ in 1:3; step!(st); end
    synchronize(st)
    t = @elapsed begin
        for _ in 1:nsteps; step!(st); end
        synchronize(st)
    end
    N^3 * nsteps / t / 1e6, (nonlinear ? st.iters / st.solves : 0.0)
end
function sec_perf()
    say("== 5. throughput (Mcell-updates/s = N^3 * steps / wall time), periodic box ==")
    if gpu
        for (T, N) in ((Float32, 128), (Float64, 128), (Float32, 64))
            for key in (:yee2, :compact4)
                v, _ = bench(backend, T, key, N)
                vd, _ = bench(backend, T, key, N; dispersive = true)
                vn, it = bench(backend, T, key, N; nonlinear = true, nsteps = 20)
                say(@sprintf("  GPU %-7s N=%3d %-9s vacuum %7.1f | LiNbO3 linear (3 Lorentz poles/axis) %7.1f | + chi2 tensor %7.1f Mcell/s (%.1f Jacobi it/step)",
                             T, N, key, v, vd, vn, it))
            end
        end
    end
end
function sec_cpuperf()
    say("== 5b. CPU throughput (KernelAbstractions CPU backend, $(Threads.nthreads()) threads) ==")
    for key in (:yee2, :compact4)
        v, _ = bench(CPU(), Float32, key, 48; nsteps = 40)
        vd, _ = bench(CPU(), Float32, key, 48; dispersive = true, nsteps = 20)
        vn, it = bench(CPU(), Float32, key, 48; nonlinear = true, nsteps = 15)
        say(@sprintf("  CPU Float32 N=48 %-9s vacuum %7.2f | LiNbO3 linear %7.2f | + chi2 %7.2f Mcell/s (%.1f it/step)", key, v, vd, vn, it))
    end
end

function sec_summary()
    open(joinpath(OUT, "summary.txt"), "w") do io
        println(io, "MetaFD 3D nonlinear dispersive Maxwell FDTD (src/fdtd3d.jl) -- verification, scripts/40_fdtd3d.jl")
        for s in ("kerr", "conv", "energy", "cfl", "shg1d", "shg3d", "perf", "cpuperf")
            fn = joinpath(OUT, "$s.txt")
            isfile(fn) && (println(io); write(io, read(fn, String)))
        end
    end
    print(read(joinpath(OUT, "summary.txt"), String))
end

const SECTIONS = Dict("kerr" => sec_kerr, "conv" => sec_conv, "energy" => sec_energy, "cfl" => sec_cfl,
                      "shg1d" => sec_shg1d, "shg3d" => sec_shg3d, "perf" => sec_perf, "cpuperf" => sec_cpuperf)
if SECTION == "summary"
    sec_summary()
elseif SECTION == "all"
    for s in ("kerr", "conv", "energy", "cfl", "shg1d", "shg3d", "perf", "cpuperf"); section(SECTIONS[s], s); end
    sec_summary()
else
    section(SECTIONS[SECTION], SECTION)
end
