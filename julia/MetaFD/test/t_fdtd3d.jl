# Core regression tests of the 3D compact-4 nonlinear dispersive FDTD (add-on src/fdtd3d.jl), KernelAbstractions CPU().
# References: scripts/40_fdtd3d.jl sections kerr|conv|energy|cfl|shg1d and results/fdtd3d/{conv,energy,cfl,shg1d}.txt;
# README "Operator"/"Energy" findings (orders 4.00, CFL = 1/(√3 ρ) to 3e-7, discrete energy to 1.6e-13).
using KernelAbstractions, LinearAlgebra, Random
addon("fdtd3d.jl")
const F3_BK = KernelAbstractions.CPU()

"Independent staggered modified wavenumber κ(θ) (Lele family; coefficients typed in here, not taken from src)."
f3_kappa(key, θ) = key === :yee2 ? 2sin(θ / 2) :
                   key === :exp4 ? (2 * 9 / 8 * sin(θ / 2) - 2 / 24 * sin(3θ / 2)) :
                   key === :compact4 ? 2 * 12 / 11 * sin(θ / 2) / (1 + 2 / 22 * cos(θ)) :
                   key === :compact6 ? (2 * 63 / 62 * sin(θ / 2) + 2 * 17 / 186 * sin(3θ / 2)) / (1 + 2 * 9 / 62 * cos(θ)) :
                   error("key")
f3_rho(key) = maximum(f3_kappa(key, θ) for θ in range(0, π; length = 20001)) / 2

"Plane wave k = 2π(1,2,1), E0 = (1,0,-1) in the periodic unit box to t = Tend (as plane_wave in scripts/40_fdtd3d.jl)."
function f3_plane_wave(key, N; ws = nothing, Tend = 0.5, courant = 0.25, T = Float64, backend = F3_BK)
    k = 2π .* (1.0, 2.0, 1.0); ω = norm(k); E0 = (1.0, 0.0, -1.0); kh = k ./ ω
    H0 = (kh[2] * E0[3] - kh[3] * E0[2], kh[3] * E0[1] - kh[1] * E0[3], kh[1] * E0[2] - kh[2] * E0[1])
    st = FDTD3D(backend, T, (N, N, N), 1.0 / N; scheme = key, courant = courant)
    ns = ceil(Int, Tend / st.dt); dt = Tend / ns; st.dt = T(dt)
    tH = ws === nothing ? -dt / 2 : 0.0
    ph(x, y, z) = k[1] * x + k[2] * y + k[3] * z
    set_fields!(st, (a, x, y, z) -> E0[a] * sin(ph(x, y, z)), (a, x, y, z) -> H0[a] * sin(ph(x, y, z) - ω * tH))
    for _ in 1:ns
        ws === nothing ? step!(st) : step_composed!(st, ws, dt)
    end
    err = 0.0; nrm = 0.0
    for a in 1:3
        E = Array(st.E[a])
        for i in 1:N, j in 1:N, l in 1:N
            ex = E0[a] * sin(ph(coordsE(st, a, i, j, l)...) - ω * Tend)
            err += (E[i, j, l] - ex)^2; nrm += ex^2
        end
    end
    sqrt(err / nrm), st
end

"Exact discrete plane wave of the leapfrog + staggered scheme: K_a = κ(k_a h)/h, ω_l = |K|, ω from 2 sin(ω dt/2)/dt = ω_l."
function f3_discrete_mode(key, N, nsteps; courant = 0.4, mvec = (1, 2, 1))
    h = 1.0 / N
    st = FDTD3D(F3_BK, Float64, (N, N, N), h; scheme = key, courant = courant)
    dt = Float64(st.dt)
    k = 2π .* mvec; K = f3_kappa.(key, k .* h) ./ h; ωl = norm(K); ω = 2 / dt * asin(ωl * dt / 2)
    E0 = cross(collect(K), [0.3, -1.0, 0.7]); E0 ./= norm(E0)
    H0 = cross(collect(K), E0) ./ ωl
    ph(x, y, z) = k[1] * x + k[2] * y + k[3] * z
    set_fields!(st, (a, x, y, z) -> E0[a] * sin(ph(x, y, z)), (a, x, y, z) -> H0[a] * sin(ph(x, y, z) + ω * dt / 2))
    for _ in 1:nsteps; step!(st); end
    t = nsteps * dt; err = 0.0
    for a in 1:3
        E = Array(st.E[a])
        err = max(err, maximum(abs(E[i, j, l] - E0[a] * sin(ph(coordsE(st, a, i, j, l)...) - ω * t)) for i in 1:N, j in 1:N, l in 1:N))
    end
    err, ω, norm(k)
end

"random E, H on a periodic N³ box, nsteps: does max|E| grow by > 1e3? (grows in scripts/40_fdtd3d.jl)"
function f3_grows(key, S; N = 8, nsteps = 300)
    st = FDTD3D(F3_BK, Float64, (N, N, N), 1.0 / N; scheme = key, courant = S)
    rng = Random.Xoshiro(7)
    for a in 1:3
        copyto!(st.E[a], randn(rng, N, N, N)); copyto!(st.H[a], randn(rng, N, N, N))
    end
    m0 = maximum(maximum(abs, st.E[a]) for a in 1:3)
    for _ in 1:nsteps; step!(st); end
    !(maximum(maximum(abs, st.E[a]) for a in 1:3) < 1e3 * m0)
end

"energy_run of scripts/40_fdtd3d.jl (2-pole Lorentz ε_inf = 2, χ3, smooth + random E) on a small box; returns W(t)."
function f3_energy_run(; N = 10, nsteps = 200, δ = 0.0, kerr = :energy, chi3 = 0.05, chi2 = (0.0, 0.0, 0.0),
                       debye = false, courant = 0.4, interp = :int4, every = 1)
    m = Material(eps_inf = 2.0, poles = [lorentz(1.5, 8.0, δ), lorentz(0.5, 20.0, δ)],
                 debye = debye ? [MetaFD.Debye(1.0, 0.05)] : MetaFD.Debye[])
    st = FDTD3D(F3_BK, Float64, (N, N, N), 1.0 / N; scheme = :compact4, mats = (m, m, m), chi3 = chi3, chi2 = chi2,
                kerr = kerr, courant = courant, interp = interp)
    f(a, x, y, z) = a == 1 ? sin(2π * y) + 0.3cos(4π * z) + 0.2sin(2π * (x + z)) :
                    a == 2 ? 0.8cos(2π * z) + 0.2sin(2π * x) + 0.1cos(6π * x) : 0.7sin(2π * x) + 0.4cos(2π * (x + y))
    set_fields!(st, f, (a, x, y, z) -> 0.3f(mod1(a + 1, 3), z, x, y))
    rng = Random.Xoshiro(3)
    for a in 1:3; copyto!(st.E[a], Array(st.E[a]) .+ 0.05 .* randn(rng, N, N, N)); end
    Hold = ntuple(a -> similar(st.H[a]), 3); W = Float64[]
    for n in 1:nsteps
        (n % every == 0 || n == 1) ? push!(W, step_energy!(st, Hold)) : step!(st)
    end
    W, st
end

@testset "fdtd3d: exact discrete plane-wave dispersion (all operators)" begin
    # The leapfrog + staggered scheme propagates sin(k·x) exactly with ω from 2 sin(ω dt/2)/dt = |K|, K_a = κ(k_a h)/h.
    for key in (:yee2, :exp4, :compact4, :compact6)
        err, ω, kex = f3_discrete_mode(key, 12, 60)
        @test err < 1e-11
    end
    # numerical phase error at 10 ppw (README "Operator"): compact4 4.6e-4, Yee 1.6e-2. (exp4 is 7.0e-4, only 1.5×
    # worse than compact4: the README's "16× lower than exp4" does not match the operator's symbol.)
    θ = 2π / 10
    @test abs(f3_kappa(:compact4, θ) / θ - 1) ≈ 4.6e-4 rtol = 0.01
    @test abs(f3_kappa(:yee2, θ) / θ - 1) ≈ 1.6e-2 rtol = 0.03
    @test abs(f3_kappa(:exp4, θ) / θ - 1) ≈ 7.0e-4 rtol = 0.02
    # the src operator symbol agrees with the independent one typed in here
    @test all(MetaFD.modified_wavenumber(STAGGERED[k], θ) ≈ f3_kappa(k, θ) for k in (:yee2, :exp4, :compact4, :compact6))
end

@testset "fdtd3d: plane-wave convergence order (yee2 2, compact4+Yoshida4 4) and golden errors" begin
    Ns = tier_on(:full) ? [16, 24, 32, 48] : [16, 24, 32]
    e2 = [f3_plane_wave(:yee2, N)[1] for N in Ns]
    e4 = [f3_plane_wave(:compact4, N; ws = YOSHIDA4)[1] for N in Ns]
    @info "fdtd3d conv yee2 $(e2) compact4/Y4 $(e4)"
    @test conv_order(1 ./ Ns, e2) ≈ 2 atol = 0.03
    @test conv_order(1 ./ Ns, e4) ≈ 4 atol = 0.03
    # results/fdtd3d/conv.txt (GPU Float64; the CPU run agrees to 1.3e-17): yee2 leapfrog N=16 1.312e-01,
    # compact4/Yoshida4 N=16 7.681549171116e-03, N=24 1.516e-03, N=32 4.794e-04
    @test e2[1] ≈ 1.312e-1 rtol = 1e-3
    @test e4[1] ≈ 7.681549171116e-3 rtol = 1e-10
    @test e4[2] ≈ 1.516e-3 rtol = 1e-3
    @test e4[3] ≈ 4.794e-4 rtol = 1e-3
    # compact4 with plain leapfrog is limited by the 2nd-order time stepping (orders 1.45..1.89 in conv.txt)
    @test f3_plane_wave(:compact4, 16)[1] ≈ 1.287e-2 rtol = 1e-3
    golden("fdtd3d", "conv_c4_Y4_N16" => e4[1], "conv_yee2_N16" => e2[1]; rtol = 1e-9)
end

@testset "fdtd3d: CFL limit 1/(√3 ρ) (stable just below, unstable just above)" begin
    # results/fdtd3d/cfl.txt: measured = theory to 3e-7 for yee2, exp4, compact4, compact6
    for key in (:yee2, :compact4)
        Sth = 1 / (sqrt(3) * f3_rho(key))
        @test Sth ≈ 1 / (sqrt(3) * stability_rho(STAGGERED[key])) rtol = 1e-6
        @test !f3_grows(key, 0.99Sth)
        @test f3_grows(key, 1.01Sth)                 # negative test: unstable Courant number is detected
    end
    @test 1 / (sqrt(3) * f3_rho(:compact4)) ≈ 0.481125 atol = 1e-6
    # default dt is 0.9 × the limit
    st = FDTD3D(F3_BK, Float64, (8, 8, 8), 0.1)
    @test st.dt / 0.1 ≈ 0.9 / (sqrt(3) * stability_rho(STAGGERED[:compact4])) rtol = 1e-12
end

@testset "fdtd3d: discrete energy (lossless exact, damped/Debye monotone, pointwise Kerr drifts)" begin
    # energy.txt: lossless Lorentz + Kerr(energy law) |W-W0|/W0 = 1.6e-13 over 10^4 steps; pointwise 5e-4;
    # damped and Debye monotone non-increasing.
    W, st = f3_energy_run()
    @test maximum(abs.(W .- W[1])) / W[1] < 1e-13
    @test st.fails == 0 && st.maxres < 1e-14
    Wa, _ = f3_energy_run(; interp = :avg2)
    @test maximum(abs.(Wa .- Wa[1])) / Wa[1] < 1e-13
    Wp, _ = f3_energy_run(; kerr = :pointwise)
    @test maximum(abs.(Wp .- Wp[1])) / Wp[1] > 1e-8          # the pointwise law is not energy-exact
    for kw in ((; δ = 0.5), (; debye = true))
        Wd, _ = f3_energy_run(; nsteps = 120, kw...)
        @test all(diff(Wd) .<= 1e-13 * Wd[1])
        @test Wd[end] < (1 - 1e-3) * Wd[1]
    end
    # χ2 (3m) energy defect is O(dt²) (energy.txt: orders 1.82, 1.94)
    ds = map(tier_on(:full) ? (0.2, 0.1, 0.05) : (0.2, 0.1)) do S
        st0 = FDTD3D(F3_BK, Float64, (8, 8, 8), 1 / 8; courant = S)
        ns = round(Int, 0.5 / Float64(st0.dt))
        Wc, _ = f3_energy_run(; N = 8, nsteps = ns, chi3 = 0.0, chi2 = (0.02, 0.01, 0.05), courant = S, every = 2)
        maximum(abs.(Wc .- Wc[1])) / Wc[1]
    end
    @info "fdtd3d χ2 energy defect vs Courant $(ds)"
    @test all(1.6 .< log2.(ds[1:end-1] ./ ds[2:end]) .< 2.4)
    golden("fdtd3d", "energy_kerr_N10_W0" => W[1]; rtol = 1e-12)
end

@testset "fdtd3d: node laws (vector energy-Kerr identity, 3m χ2 tensor)" begin
    rng = Random.Xoshiro(1); mx = 0.0
    for _ in 1:20_000
        a = randn(rng, 3) .* exp(randn(rng)); b = randn(rng, 3) .* exp(randn(rng)); χ = rand(rng)
        Ma = collect(node_law(a..., b..., 0.0, 0.0, 0.0, χ, true))     # M(a; b)
        Mb = collect(node_law(b..., b..., 0.0, 0.0, 0.0, χ, false))    # M0(b)
        dD = Ma .- Mb
        e = dot((a .+ b) ./ 2, dD) - 0.75χ * (dot(a, a)^2 - dot(b, b)^2)
        mx = max(mx, abs(e) / (χ * (dot(a, a)^2 + dot(b, b)^2)))
    end
    @test mx < 1e-13
    # consistency: dD - [D(a) - D(b)] = O(|a-b|³)
    b = [0.3, -0.2, 0.5]; v = [0.1, 0.4, -0.3]
    d(ε) = norm(collect(node_law((b .+ ε .* v)..., b..., 0.0, 0.0, 0.0, 0.7, true)) .-
                collect(node_law((b .+ ε .* v)..., b..., 0.0, 0.0, 0.0, 0.7, false)))
    @test d(1e-2) / d(5e-3) ≈ 8 rtol = 1e-6
    # χ2 of class 3m with z the optic axis (Boyd Table 1.5.2 / Kleinman): P = ∇Ψ
    c31, c22, c33 = 0.3, 0.2, 0.5; a = [0.7, -0.4, 1.1]
    P = collect(node_law(a..., a..., c31, c22, c33, 0.0, false))
    Pref = [2c31 * a[1] * a[3] - 2c22 * a[1] * a[2], -c22 * a[1]^2 + c22 * a[2]^2 + 2c31 * a[2] * a[3],
            c31 * (a[1]^2 + a[2]^2) + c33 * a[3]^2]
    @test P ≈ Pref rtol = 1e-14
    Ψ(x) = c31 * (x[1]^2 + x[2]^2) * x[3] + c33 * x[3]^3 / 3 - c22 * x[1]^2 * x[2] + c22 * x[2]^3 / 3
    g = [(Ψ(a .+ 1e-6 .* e) - Ψ(a .- 1e-6 .* e)) / 2e-6 for e in eachcol(Matrix(1.0I, 3, 3))]
    @test P ≈ g rtol = 1e-8
end

@testset "fdtd3d: uniform-field constitutive solve (Kerr pointwise / χ2 / Lorentz static)" begin
    # with a spatially uniform field the int4 interpolation is the identity and the solve must return the root of
    # ε E + N(E) = D  for each component, where for the pointwise Kerr law N = χ3|E|²E and for χ2 N = ∇Ψ.
    for (chi2, chi3, kerr) in (((0.0, 0.0, 0.0), 0.2, :pointwise), ((0.03, 0.02, 0.08), 0.0, :energy))
        m = Material(eps_inf = 2.5)
        st = FDTD3D(F3_BK, Float64, (6, 6, 6), 0.1; mats = (m, m, m), chi2 = chi2, chi3 = chi3, kerr = kerr)
        Dv = (0.4, -0.3, 0.6)
        for a in 1:3; fill!(st.dD[a], Dv[a]); end
        constitutive!(st)
        e = [Array(st.E[a])[3, 2, 4] for a in 1:3]
        @test all(a -> maximum(abs.(Array(st.E[a]) .- e[a])) < 1e-15, 1:3)
        res = 2.5 .* e .+ collect(node_law(e..., e..., chi2..., chi3, false)) .- collect(Dv)
        @test maximum(abs.(res)) < 1e-14
    end
    # static (ω → 0) Lorentz response: after many steps with a constant dD the field settles to D/(ε_inf + Δε)
    m = Material(eps_inf = 2.0, poles = [lorentz(1.5, 8.0, 3.0)])
    st = FDTD3D(F3_BK, Float64, (4, 4, 4), 0.1; mats = (m, m, m))
    fill!(st.dD[3], 0.7); constitutive!(st)
    for _ in 1:3000; fill!(st.dD[3], 0.0); constitutive!(st); end
    @test Array(st.E[3])[1, 1, 1] ≈ 0.7 / 3.5 rtol = 1e-8
end

@testset "fdtd3d: χ2 SHG in a phase-matched (non-dispersive) periodic box: |E2| = ω c33 E0² t/(2n²)" begin
    # Forward plane wave E_z = E0 sin(kx - ωt) in ε = n² with c33 (Pz = c33 Ez²). No dispersion -> phase matched:
    # undepleted SVEA growth of the 2k mode, linear in t (∝ L, so the SH intensity ∝ L²) and ∝ E0² (∝ I_ω).
    function shg_box(E0, c33, tend; N = 32, n = 2.0)
        m = Material(eps_inf = n^2); k = 2π; ω = k / n
        st = FDTD3D(F3_BK, Float64, (N, 4, 4), 1.0 / N; mats = (m, m, m), chi2 = (0.0, 0.0, c33), courant = 0.3)
        dt = Float64(st.dt)
        set_fields!(st, (a, x, y, z) -> a == 3 ? E0 * sin(k * x) : 0.0,
                    (a, x, y, z) -> a == 2 ? -n * E0 * sin(k * x + ω * dt / 2) : 0.0)
        ns = round(Int, tend / dt)
        for _ in 1:ns; step!(st); end
        Ez = Array(st.E[3])[:, 1, 1]; x = [coordsE(st, 3, i, 1, 1)[1] for i in 1:N]
        2 / N * abs(sum(Ez .* cis.(-2k .* x))), ns * dt, ω, n
    end
    a1, t1, ω, n = shg_box(0.05, 0.05, 1.0)
    @test a1 / (ω * 0.05 * 0.05^2 * t1 / (2n^2)) ≈ 1 atol = 0.03
    a2, t2, _, _ = shg_box(0.05, 0.05, 2.0)
    @test (a2 / a1) / (t2 / t1) ≈ 1 atol = 0.02                 # amplitude ∝ L  (intensity ∝ L²)
    a3, _, _, _ = shg_box(0.10, 0.05, 1.0)
    @test a3 / a1 ≈ 4 rtol = 0.01                                # amplitude ∝ E0² (intensity ∝ I_ω²)
    a4, _, _, _ = shg_box(0.05, 0.10, 1.0)
    @test a4 / a1 ≈ 2 rtol = 1e-3                                # ∝ c33
    a0, _, _, _ = shg_box(0.05, 0.0, 1.0)
    @test a0 < 1e-13                                             # no χ2, no SH
    golden("fdtd3d", "shg_box_a1" => a1; rtol = 1e-8)
end

@testset "fdtd3d: quasi-1D LiNbO3 χ2 run equals the 1D solver; CPML absorbs" begin
    # shg1d.txt: 3D (y,z periodic) vs NLMaxwell1D with the same scheme: max|Ez_3D - E_1D| = 1.5e-14 (rel 1.4e-13),
    # Ex = Ey = 0 exactly. Here a shorter domain and run.
    u = Units(); λ = 1.064; ω = 2π / λ
    mLN = lithium_niobate(:e); mo = lithium_niobate(:o)
    c33 = chi2_norm(u, 25.0); c31 = chi2_norm(u, 4.4); c22 = chi2_norm(u, 2.1)
    mE = Material(name = "LN-e", eps_inf = mLN.eps_inf, poles = mLN.poles, chi2 = c33)
    mO = Material(name = "LN-o", eps_inf = mo.eps_inf, poles = mo.poles)
    h = 0.02; nx = 200; npml = 30; isrc = 45; dt = 0.4h
    st = FDTD3D(F3_BK, Float64, (nx, 4, 4), h; periodic = (false, true, true), npml = (npml, 0, 0), dt = dt,
                mats = (mO, mO, mE), chi2 = (c31, c22, c33))
    s1 = NLMaxwell1D(nx, h, [mE], ones(Int, nx); scheme = :compact4, periodic = false, npml = npml, dt = dt)
    prof = ones(4, 4); Jamp = 2 * sellmeier_LN(λ, :e) / h
    T0 = 1.5; t0 = 3T0
    src(t) = 0.1 * exp(-((t - t0) / T0)^2) * sin(ω * t)
    md = 0.0; mE1 = 0.0
    for n in 1:2600
        amp = Jamp * src(st.t)
        step!(st; src = (3, 1, isrc, prof, amp)); step!(s1; src = (isrc, amp))
        if n % 50 == 0
            md = max(md, maximum(abs.(Array(st.E[3])[:, 2, 3] .- s1.E))); mE1 = max(mE1, maximum(abs, s1.E))
        end
    end
    @test md / mE1 < 1e-12
    @test maximum(abs, Array(st.E[1])) == 0 && maximum(abs, Array(st.E[2])) == 0
    # after the pulse has left through the CPML the residual field is small
    @test maximum(abs, Array(st.E[3])) / mE1 < 2e-3
    @test st.fails == 0
end

@testset "fdtd3d: determinism, Float32, errors" begin
    e1, s1 = f3_plane_wave(:compact4, 12; ws = YOSHIDA4, Tend = 0.2)
    e2, s2 = f3_plane_wave(:compact4, 12; ws = YOSHIDA4, Tend = 0.2)
    @test all(Array(s1.E[a]) == Array(s2.E[a]) for a in 1:3)
    @test all(Array(s1.H[a]) == Array(s2.H[a]) for a in 1:3)
    e32, s32 = f3_plane_wave(:compact4, 12; ws = YOSHIDA4, Tend = 0.2, T = Float32)
    @test eltype(s32.E[1]) == Float32
    @test e32 ≈ e1 rtol = 1e-3
    # a strongly nonlinear (defocusing beyond the turning point) solve fails loudly
    st = FDTD3D(F3_BK, Float64, (4, 4, 4), 0.1; chi3 = -1.0, maxit = 5)
    for a in 1:3; fill!(st.dD[a], 5.0); end
    @test_logs (:warn, r"not converged") match_mode = :any constitutive!(st)
    @test st.fails == 1
end

tier_on(:gpu) && @eval Main using CUDA        # separate top-level statement (world age)
if tier_on(:gpu)
    @testset "fdtd3d: CUDA = CPU (plane wave)" begin
        eg, _ = f3_plane_wave(:compact4, 16; ws = YOSHIDA4, backend = CUDA.CUDABackend())
        @test eg ≈ 7.681549171116e-3 rtol = 1e-10            # conv.txt: GPU vs CPU diff 1.3e-17
    end
end
