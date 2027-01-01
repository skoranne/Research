# Core regression tests: src/euv_fdtd.jl (module EUVFDTD, CW complex-field FDTD for EUV masks; scripts/61_euv_fdtd.jl).
# References: results/euv_fdtd/summary.txt ("PLANAR STACK", "1D L/S ls64_11 vs Li M320") and the formulation notes in the
# src header.  Fast tier: analytic TMM, discrete dispersion, planar FDTD at h = 1 nm on a 3 nm cell (2 incidences).
using LinearAlgebra, Test, KernelAbstractions
addon("euv_fdtd.jl")
const EU = Main.EUVFDTD

"Independent characteristic-matrix (Born & Wolf) s-pol reflection of layers (ε, d) top->bottom on εsub, from εinc."
function euv_tmm_s(εinc, layers, εsub, k0, kp)
    kz(ε) = (s = sqrt(complex(ε * k0^2 - kp^2)); imag(s) < 0 ? -s : s)
    M = Matrix{ComplexF64}(I, 2, 2)
    for (ε, d) in layers
        q = kz(ε); δ = q * d
        M = M * [cos(δ) -im*sin(δ)/q; -im*q*sin(δ) cos(δ)]
    end
    qi = kz(εinc); qs = kz(εsub)
    # E_t, H_t continuity: [1+r ; qi(1-r)] = M [t ; qs t]
    A = M * [1.0, qs]
    (A[1] * qi - A[2]) / (A[1] * qi + A[2])
end

@testset "EUV TMM: Fresnel, half-/quarter-wave layers, independent transfer matrix, s/p degeneracy at normal incidence" begin
    k0 = 2π / 13.5
    n = 0.9 + 0.02im; ε = n^2
    @test EU.tmm_gamma(1.0 + 0im, Tuple{ComplexF64,Float64}[], ε, k0, 0.0, :s) ≈ (1 - n) / (1 + n) rtol = 1e-14
    @test EU.tmm_gamma(1.0 + 0im, Tuple{ComplexF64,Float64}[], ε, k0, 0.0, :p) ≈ (1 - n) / (1 + n) rtol = 1e-14
    # half-wave lossless layer is invisible; quarter-wave layer with n1 = sqrt(n_s) is anti-reflecting
    ns = 1.44
    @test EU.tmm_gamma(1.0 + 0im, [(4.0 + 0im, 13.5 / 4)], ns^2 + 0im, k0, 0.0, :s) ≈ (1 - ns) / (1 + ns) atol = 1e-13
    @test abs(EU.tmm_gamma(1.0 + 0im, [(ns + 0im, 13.5 / (4sqrt(ns)))], ns^2 + 0im, k0, 0.0, :s)) < 1e-13
    # full EUV stack (open frame) vs the independent characteristic-matrix s reflection, at 6° and for an evanescent order
    prob = EU.euv_problem(Lx = 4.0)
    ls = vcat([(l.bg, l.z1 - l.z0) for l in sort(prob.layers; by = l -> -l.z1)], prob.ml)
    kp = k0 * sind(6)
    @test EU.tmm_gamma(prob.eps_above, ls, prob.eps_sub, k0, kp, :s) ≈ euv_tmm_s(1.0, ls, prob.eps_sub, k0, kp) rtol = 1e-9
    # evanescent order (kp = 1.3 k0): tunnelling through 60 nm of vacuum, |Γ| ~ e^{-2κ·60 nm} ≈ 1e-22; the stable
    # recursion keeps it finite and tiny (the characteristic matrix loses it to round-off, |r| ~ 1e-16)
    ge = EU.tmm_gamma(prob.eps_above, ls, prob.eps_sub, k0, 1.3k0, :s)
    @test isfinite(ge) && abs(ge) < 1e-20
    # Bragg multilayer: |r| ≈ 0.86 at 6° (open), lossy stack passive |r| < 1 for every order
    r = EU.stack_reflection(prob, EU.Incidence(6.0, 0.0, 1, 0))
    @test abs(r.rs) ≈ 0.8601109953240834 rtol = 1e-10
    @test all(abs(EU.tmm_gamma(1.0 + 0im, ls, prob.eps_sub, k0, kp, pol)) < 1 for kp in (0.0, 0.2k0, 0.9k0, 2k0), pol in (:s, :p))
    # s and p are degenerate at normal incidence: r_p = -(tangential ratio) = -r_s
    r0s = EU.stack_reflection(prob, EU.Incidence(0.0, 0.0, 1, 0)).rs
    r0p = EU.stack_reflection(prob, EU.Incidence(0.0, 0.0, 0, 1)).rp
    @test r0p ≈ -r0s rtol = 1e-13
    full = EU.euv_problem(Lx = 4.0, absorber_bg = EU.N_TaBN^2)
    rf = EU.stack_reflection(full, EU.Incidence(6.0, 0.0, 1, 0)).rs
    golden("euv", "tmm_open_rs6_re" => real(r.rs), "tmm_open_rs6_im" => imag(r.rs),
           "tmm_full_rs6_re" => real(rf), "tmm_full_rs6_im" => imag(rf); rtol = 1e-10)
    @test abs(rf) ≈ 0.1355583881223411 rtol = 1e-10              # TaBN 60 nm absorber kills the ML reflection
end

@testset "discrete dispersion: mw(θ) for yee2/compact4, order of accuracy, solve_theta inverts it (complex θ)" begin
    y = MetaFD.STAGGERED[:yee2]; c = MetaFD.STAGGERED[:compact4]
    for θ in (0.1, 0.5, 1.2)
        @test EU.mwc(y, θ) ≈ 2sin(θ / 2) rtol = 1e-14
    end
    e1 = abs(EU.mwc(c, 0.2) - 0.2); e2 = abs(EU.mwc(c, 0.1) - 0.1)
    @test log2(e1 / e2) ≈ 5 atol = 0.05                          # 4th-order operator: θ − mw(θ) = O(θ⁵)
    @test log2(abs(EU.mwc(y, 0.2) - 0.2) / abs(EU.mwc(y, 0.1) - 0.1)) ≈ 3 atol = 0.05
    # derivative used by Newton
    for θ in (0.3 + 0.01im, 1.0 + 0.2im)
        @test EU.dmwc(c, θ) ≈ (EU.mwc(c, θ + 1e-6) - EU.mwc(c, θ - 1e-6)) / 2e-6 rtol = 1e-8
    end
    for tgt in (0.4 + 0.0im, 0.7 + 0.03im, 0.2 + 0.5im)
        θ, ok = EU.solve_theta(c, tgt)
        @test ok && abs(EU.mwc(c, θ) - tgt) < 1e-12 && imag(θ) > -1e-12
    end
end

@testset "EUV FDTD planar stack (compact4, h = 1 nm, F64 CPU): vacuum leakage, TaBN stack vs TMM, determinism" begin
    incs = [EU.Incidence(6.0, 0.0, 1, 0), EU.Incidence(0.0, 0.0, 0, 1)]
    # all-vacuum problem: nothing should be reflected (TFSF + CPML leakage only; measured 5.4e-6)
    vac = EU.euv_problem(Lx = 3.0, ncap = 1.0 + 0im, nsi = 1.0 + 0im, nmo = 1.0 + 0im, nsub = 1.0 + 0im)
    rv, _ = EU.solve_euv(CPU(), Float64, vac, incs; h = 1.0, scheme = :compact4, tol = 1e-10, maxper = 130)
    @test maximum(max(abs(v[1]), abs(v[2])) for v in values(rv)) < 2e-5
    # TaBN absorber + Ru + ML: |r - r_TMM| measured 2.1e-4 (6° s) / 2.8e-4 (normal p) at h = 1 (1.7e-3 / 1.9e-3 with average = :box)
    full = EU.euv_problem(Lx = 3.0, absorber_bg = EU.N_TaBN^2)
    refs = [EU.stack_reflection(full, i) for i in incs]
    res, st = EU.solve_euv(CPU(), Float64, full, incs; h = 1.0, scheme = :compact4, tol = 1e-9, maxper = 300)
    errs = [(r = res[(j, 0, 0)]; max(abs(r[1] - refs[j].rs), abs(r[2] - refs[j].rp))) for j in 1:2]
    @test all(errs .< 4e-4)
    @test all(errs .> 2e-5)                                      # (a too-good answer means the test is not testing)
    @test st.info[:periods] < 300                                # converged to tol
    r1 = res[(1, 0, 0)]
    @test abs(r1[2]) < 1e-12                                     # s in → no p out (planar, φ = 0)
    golden("euv", "fdtd_full_c4_cubic_h1_rs6_re" => real(r1[1]), "fdtd_full_c4_cubic_h1_rs6_im" => imag(r1[1]),
           "fdtd_full_c4_cubic_h1_rpN_re" => real(res[(2, 0, 0)][2]), "fdtd_full_c4_cubic_h1_rpN_im" => imag(res[(2, 0, 0)][2]); rtol = 1e-7)
    # the box average and 16 absorbing cells, the settings of all results before 2026-12-30
    rb, _ = EU.solve_euv(CPU(), Float64, full, incs; h = 1.0, scheme = :compact4, average = :box, npml = 16, tol = 1e-9, maxper = 300); r1 = rb[(1, 0, 0)]
    golden("euv", "fdtd_full_c4_h1_rs6_re" => real(r1[1]), "fdtd_full_c4_h1_rs6_im" => imag(r1[1]),
           "fdtd_full_c4_h1_rpN_re" => real(rb[(2, 0, 0)][2]), "fdtd_full_c4_h1_rpN_im" => imag(rb[(2, 0, 0)][2]); rtol = 1e-7)
    res2, _ = EU.solve_euv(CPU(), Float64, full, incs; h = 1.0, scheme = :compact4, tol = 1e-9, maxper = 300)
    @test all(res2[k] == res[k] for k in keys(res))             # repeat: bit-identical
end

@testset "solve_theta finds the decaying root for every scheme, evanescent orders beyond the stencil limit included" begin
    c = MetaFD.STAGGERED[:compact4]
    # bottom order (-49, 52) of ch128, incidence C033, h = 1: Newton from five starting points failed and the order was dropped
    t = 0.00012494436706652514 + 3.114968748170508im
    θ, ok = EU.solve_theta(c, t)
    @test ok && abs(EU.mwc(c, θ) - t) < 1e-12 && real(θ) > 1.2 && imag(θ) > 3.2
    for sch in (:yee2, :exp4, :compact4, :compact6)
        s = MetaFD.STAGGERED[sch]
        @test all(Iterators.product((1e-4, 0.05, 0.4, 0.9), (0.0, 1e-3, 0.3, 1.0, 2.0, 2.4, 2.6, 3.1, 3.4, 5.0))) do (a, b)
            q = complex(a, b); θ, ok = EU.solve_theta(s, q)
            ok && abs(EU.mwc(s, θ) - q) < 1e-10 * max(1, abs(q)) && imag(θ) > -1e-12
        end
        # on the propagating branch the root is the one next to the target (mwc(θ) ≈ θ), not an alias
        @test all(θ0 -> abs(EU.solve_theta(s, complex(EU.mwc(s, θ0)))[1] - θ0) < 1e-10, (0.05, 0.3, 0.6, 1.0))
    end
end

@testset "EUV FDTD monitors: growth check and error estimate on synthetic histories" begin
    flat = [1.1 - 0.5exp(-n / 8) + 0.002sin(n) for n in 1:200]
    @test all(n -> EU.check_growth(flat[1:n]) === nothing, 1:200)
    grow = [1.1 + 1e-4 * exp(0.15n) for n in 1:200]
    first_ = findfirst(n -> try; EU.check_growth(grow[1:n]); false; catch; true; end, 1:200)
    @test 60 <= first_ <= 90 && grow[first_] < 10              # caught before it is large
    @test_throws ErrorException EU.check_growth([flat[1:50]; 20.0])
    @test_throws ErrorException EU.check_growth([1.0, NaN])
    # geometric and oscillating algebraic tails: the estimate is not below the true distance and not absurdly above it
    mk(f, n) = [Dict((1, 0, 0) => (complex(1 + f(m)), 0.0im)) for m in 1:n]
    # (over a window of w periods a tail e^{-n/5} shrinks by e^{w/5}, so 3 e^{w/5} is the exact factor of the estimate there)
    for (f, slack) in ((m -> 0.5exp(-m / 5), n -> 3exp(max(20, n ÷ 4) / 5)), (m -> 3cos(0.4m) / m^1.5, n -> 20)), n in (40, 100, 200)
        e = EU.tail_error(mk(f, n)); true_ = maximum(abs(f(m)) for m in n:n+16)
        true_ > 1e-14 && @test true_ <= 1.2e <= 1.2 * slack(n) * true_
    end
    @test EU.tail_error(mk(m -> 0.0, 20)) == Inf               # too short to judge
end

# 1:1 TaBN lines of pitch L (3D cell if Ly is given); at 136 nm the undamped loop grows fastest (results/euv_fdtd/stability.txt)
euv_lines(L; Ly = nothing) = EU.euv_problem(Lx = L, Ly = Ly, shapes = Tuple{EU.Rect,ComplexF64}[(EU.Rect(L / 4, 3L / 4, 0.0, L), EU.N_TaBN^2)])

@testset "EUV FDTD multilayer loop: undamped diverges and throws, damped is stable; 3D path equals 1D path" begin
    inc = [EU.inc_s(sind(6), 0.0, 0, 1)]; p = euv_lines(136.0)
    @test_throws "diverges" EU.solve_euv(CPU(), Float64, p, inc; h = 1.0, method = :march, relax = 1.0, maxper = 90)
    @test_throws ErrorException EU.EUVSim(CPU(), Float64, p, inc; h = 1.0, relax = 0.0)
    # damped: flat injection; maxper reached first gives a warning and converged = false, not a silent result
    _, st = @test_logs (:warn, r"not converged") match_mode = :any EU.solve_euv(CPU(), Float64, p, inc; h = 1.0, method = :march, tol = 1e-9, maxper = 80)
    q = st.info[:qmax]
    @test length(q) == 80 && maximum(q[60:end]) / minimum(q[60:end]) < 1.01
    @test !st.info[:converged] && 1e-9 < st.info[:err] < 0.1
    # lines in a 24 x 3 nm cell run through the 3D code (y stencils, 2D orders); the steady states are the same
    r1, s1 = EU.solve_euv(CPU(), Float64, euv_lines(24.0), inc; h = 1.0, tol = 1e-4)
    r3, s3 = EU.solve_euv(CPU(), Float64, euv_lines(24.0; Ly = 3.0), inc; h = 1.0, tol = 1e-4)
    @test s1.info[:converged] && s3.info[:converged]
    @test maximum(maximum(abs.(r3[k] .- r1[k])) for k in keys(r1)) < 1e-4
end

@testset "EUV FDTD steady! (GMRES): fixed point of the stepping, whatever the loop gain" begin
    inc = [EU.inc_s(sind(6), 0.0, 0, 1), EU.inc_s(0.0, sind(6), 1, 0)]; p = euv_lines(136.0)      # with inc[1] the loop in time diverges here
    r, st = EU.solve_euv(CPU(), Float64, p, inc[1:1]; h = 1.0, tol = 1e-4, basis = 8)              # small basis: restarts are exercised
    @test st.info[:converged] && st.info[:err] < 1e-4 && st.info[:periods] < 400
    q = st.info[:resid]; @test all(q[i+1] <= q[i] * (1 + 1e-6) for i in 1:length(q)-1) && length(q) > 8        # never increases, also across restarts
    # a steady state does not depend on how it was found: one more block of another length leaves state and orders unchanged
    u = similar(st.S, sum(length, EU.fields(st)), 1); v = similar(u)
    for (a, b) in EU.state_blocks(st, u); b .= a; end
    EU.block_map!(v, st, 3, true); @test norm(v .- u) < 1e-3 * norm(u)
    EU.load_state!(st, v); @test EU.maxchange(EU.state_orders(st), r) < 1e-4
    # multilayer reflection raised 1.5 times (|Γ| > 1: no stepping of the loop can be stable): still solved
    s2 = EU.EUVSim(CPU(), Float64, euv_lines(40.0), inc; h = 1.0); s2.W1 .*= 1.5; s2.W2 .*= 1.5
    r2 = EU.steady!(s2; tol = 1e-4); @test s2.info[:converged]
    u = similar(s2.S, sum(length, EU.fields(s2)) ÷ 2, 2); v = similar(u); for (a, b) in EU.state_blocks(s2, u); b .= a; end
    EU.block_map!(v, s2, 2, true); @test norm(v .- u) < 1e-3 * norm(u)
    # the relaxed loop in time has the same limit
    r3, s3 = EU.solve_euv(CPU(), Float64, euv_lines(40.0), inc; h = 1.0, average = :box, tol = 1e-5)
    r4, s4 = EU.solve_euv(CPU(), Float64, euv_lines(40.0), inc; h = 1.0, tol = 1e-5, method = :march)
    @test s3.info[:converged] && s4.info[:converged] && EU.maxchange(r3, r4) < 2e-5 && EU.maxchange(r2, r3) > 0.05
    # nothing incident: zero, not NaN; out of periods: a warning and converged = false; bad arguments throw
    r5, s5 = EU.solve_euv(CPU(), Float64, euv_lines(24.0), [EU.inc_s(0.0, 0.0, 0, 0)]; h = 1.0)
    @test s5.info[:converged] && all(z -> z == (0, 0), values(r5))
    _, s6 = @test_logs (:warn, r"not converged") match_mode = :any EU.solve_euv(CPU(), Float64, euv_lines(24.0), inc; h = 1.0, tol = 1e-9, maxper = 40)
    @test !s6.info[:converged] && s6.info[:periods] <= 40
    @test_throws "block" EU.steady!(s6; block = 0); @test_throws "two blocks" EU.steady!(s6; maxper = 8)
    @test_throws "method" EU.solve_euv(CPU(), Float64, euv_lines(24.0), inc; h = 1.0, method = :newton)
end

@testset "EUV material averaging: cubic weights integrate to 4th order at any edge position, box weights to 2nd; symmetry; loss stays out of the stepping" begin
    L = 24.0; rc = EU.Rect(6.3, 17.7, 0.0, L); e = EU.N_TaBN^2; p = EU.euv_problem(Lx = L, shapes = Tuple{EU.Rect,ComplexF64}[(rc, e)])
    f(x) = cispi(4x / L + 0.3); F(a, b) = (f(b) - f(a)) / (4im * π / L)                   # a smooth periodic test function and its integral
    ex = F(rc.x0, rc.x1) * (e - 1)                                                        # ∫ (ε - 1) f dx, and with 1/ε for the normal component
    function qerr(h, av)
        nx = round(Int, L / h); z = [30.0]; E = EU.smoothed_eps(p, nx, 1, h, z, true; average = av)      # mid-height: only the lateral average acts
        abs(h * sum((E[2][i, 1, 1] - 1) * f((i - 1) * h) for i in 1:nx) - ex), abs(h * sum((1 / E[1][i, 1, 1] - 1) * f((i - 0.5) * h) for i in 1:nx) - ex / (e - 1) * (1 / e - 1))
    end
    c1, c2 = qerr(1.0, :cubic), qerr(0.5, :cubic); b1, b2 = qerr(1.0, :box), qerr(0.5, :box)
    @test all(c1 .< 1e-3) && all(c2 .< c1 ./ 9) && all(c1 .< b1 ./ 5) && all(c2 .< b2 ./ 20)
    # the same in z: ∫ ε g dz over all layers
    z = collect(-40.0:0.5:100.0); g(z) = exp(-((z - 28.7) / 14)^2)
    E = EU.smoothed_eps(p, 48, 1, 0.5, z, true)[2][24, 1, :]; fine = -40:0.001:100; ref = 0.001 * sum(((0 <= t < 60) ? e : (-2.5 <= t < 0) ? EU.N_Ru^2 : t >= 60 ? 1.0 + 0im : EU.N_Si^2) * g(t) for t in fine)
    @test abs(0.5 * sum(E .* g.(z)) - ref) < 1e-4
    # 3D cell: y-uniform lines give the 1D values; exchanging x and y exchanges the components
    zz = collect(-6.0:1.0:64.0); P(r) = EU.euv_problem(Lx = L, Ly = L, shapes = Tuple{EU.Rect,ComplexF64}[(r, e)]); a = EU.smoothed_eps(P(rc), 24, 24, 1.0, zz, false); b = EU.smoothed_eps(p, 24, 1, 1.0, zz, true)
    @test all(maximum(abs, a[c] .- b[c]) < 1e-13 for c in 1:3)
    q = EU.smoothed_eps(P(EU.Rect(3.2, 9.9, 5.5, 20.1)), 24, 24, 1.0, zz, false); t = EU.smoothed_eps(P(EU.Rect(5.5, 20.1, 3.2, 9.9)), 24, 24, 1.0, zz, false)
    @test maximum(abs, q[1] .- permutedims(t[2], (2, 1, 3))) < 1e-13 && maximum(abs, q[3] .- permutedims(t[3], (2, 1, 3))) < 1e-13
    # ε'' of the weights is negative at some nodes; the stepping must not see it (it would grow), and steady! must account for it
    inc = [EU.inc_s(0.05775, 0.14578, 1, 0), EU.inc_s(0.05775, 0.14578, 0, 1)]
    @test minimum(imag, b[2]) < -1e-3
    st = EU.EUVSim(CPU(), Float64, p, inc; h = 1.0); @test !isempty(st.info[:late]) && all(maximum(abs, A) <= 1 for A in st.ca)
    @test_throws "average = :box" EU.run!(st)
    @test_throws "average" EU.EUVSim(CPU(), Float64, p, inc; h = 1.0, average = :hat); @test_throws "negative eps" EU.EUVSim(CPU(), Float64, EU.euv_problem(Lx = L, nabs = 1.0, absorber_bg = 0.9 - 0.01im), inc; h = 1.0)
    # the discrete Maxwell equation of the steady state holds with the full ε, negative part included:  curl H = -iΩ ε E at such a node
    EU.steady!(st; tol = 1e-7); ph = cis(-st.ws * st.dt / 2); l = st.info[:late][end]; i = Int(l.idx[argmax(abs.(l.coef))]); E0 = copy(st.E[l.c])
    εs = EU.smoothed_eps(p, 24, 2, 1.0, st.z, true)[l.c]; εs = (θ = st.w0 * sqrt(εs[i]); εs[i] * (EU.mwc(MetaFD.STAGGERED[:compact4], θ) / θ)^2)
    st.t = 0.0; st.ramp_T = 0.0; EU.step!(st); jump = st.E[l.c][i] - E0[i]                 # without the source: E¹ - E⁰ = dt curl H / Re ε
    @test abs(jump * real(εs) / st.dt + im * st.w0 * εs * E0[i] * ph) < 1e-5 * abs(E0[i])
end

@testset "EUV FDTD accuracy (compact4, h = 0.5): lines off the grid vs Li RCWA, 1e-4; absorbing layer at 80°" begin
    addon("rcwa.jl"); RC = Main.RCWA; k0 = 2π / 13.5; L = 24.0; s = (0.05775, 0.14578)
    p = EU.euv_problem(Lx = L, shapes = Tuple{EU.Rect,ComplexF64}[(EU.Rect(6.3, 17.7, 0.0, L), EU.N_TaBN^2)]); us = RC.UniformStack(vcat([EU.N_Ru^2], first.(p.ml)), vcat([2.5], last.(p.ml)), p.eps_sub)
    cell = RC.MaskCell(L, L, 1.0 + 0im, [RC.Rect(6.3, 17.7, 0.0, L, EU.N_TaBN^2)], 1); o = RC.orders_1d(60); LM = RC.layer_matrices(cell, o); ic = RC.Incidence(k0 * s[1], k0 * s[2])
    _, rs, rp, _ = RC.reflected_fields(RC.solve_reflection_1d(LM, o, cell, us, 60.0, k0, ic), o, cell, ic, k0)
    r, st = EU.solve_euv(CPU(), Float64, p, [EU.inc_s(s..., 1, 0), EU.inc_s(s..., 0, 1)]; h = 0.5, tol = 1e-5)
    d = [maximum(abs.(r[(q, o.G[i, 1], 0)] .- (rs[q, i], rp[q, i]))) for q in 1:2, i in 1:length(o) if haskey(r, (q, o.G[i, 1], 0))]
    @test st.info[:converged] && length(d) >= 6 && maximum(d) < 1e-4                          # measured 5.5e-5; box average 9.9e-4
    vac = EU.euv_problem(Lx = 3.0, ncap = 1.0 + 0im, nsi = 1.0 + 0im, nmo = 1.0 + 0im, nsub = 1.0 + 0im)
    leak(np) = maximum(maximum(abs.(v)) for v in values(EU.solve_euv(CPU(), Float64, vac, [EU.Incidence(80.0, 0.0, 1, 0), EU.Incidence(80.0, 0.0, 0, 1)]; h = 1.0, npml = np, tol = 1e-8)[1]))
    @test leak(24) < 2e-3 && leak(32) < 3e-4                                                  # measured 1.3e-3, 1.4e-4 (16 cells: 1.3e-2)
end

# stored orders of the spec cases (test/fixtures/euv_fdtd, written 2026-12-31): columns inc pol m n | FDTD r_s, r_p | RCWA r_s, r_p
function euv_table(file)
    T = Dict{Tuple{String,Int,Int,Int},NTuple{4,ComplexF64}}()
    for ln in eachline(joinpath(TEST_ROOT, "fixtures", "euv_fdtd", file)); startswith(ln, "#") && continue
        q = split(ln); v = parse.(Float64, q[5:12]); T[(String(q[1]), q[2] == "s" ? 1 : 2, parse(Int, q[3]), parse(Int, q[4]))] = ntuple(i -> complex(v[2i-1], v[2i]), 4); end
    T
end
euv_table_error(T) = maximum(max(abs(v[1] - v[3]), abs(v[2] - v[4])) for v in values(T))

@testset "EUV FDTD stored spec-case tables: complete, and within the accuracy target against RCWA" begin
    lines = ("ls64_11", "ls64_13", "ls88_11", "ls88_13", "ls128_11", "ls128_13")
    for c in lines
        A, B = euv_table("$(c)__h1.0_npml24.txt"), euv_table("$(c)__h0.5_npml48.txt")
        @test keys(A) == keys(B) && length(unique((k[1], k[2]) for k in keys(A))) == 12
        @test euv_table_error(A) < 1.5e-3 && euv_table_error(B) < 1e-4
    end
    for (f, n, lim) in (("ch128__h1.0_npml24", 8, 6e-4), ("pl128__h1.0_npml24", 8, 1.5e-3), ("ch128__h0.5_npml24__C033_s", 1, 1e-4), ("pl128__h0.5_npml24__C033_s", 1, 2e-4), ("clip400__h1.0_npml24__C033_p", 1, 1.5e-3))
        T = euv_table(f * ".txt"); @test length(unique((k[1], k[2]) for k in keys(T))) == n && euv_table_error(T) < lim
    end
end

@testset "EUV FDTD bad inputs throw" begin
    p = EU.euv_problem(Lx = 3.0)
    inc = [EU.Incidence(6.0, 0.0, 1, 0)]
    @test_throws ErrorException EU.EUVSim(CPU(), Float64, p, inc; h = 0.7)          # Lx/h not an integer
    @test_throws ErrorException EU.EUVSim(CPU(), Float64, EU.euv_problem(Lx = 2.0), inc; h = 1.0, scheme = :compact4)  # n < 3
    p3 = EU.euv_problem(Lx = 4.0, Ly = 4.0)
    @test_throws ErrorException EU.EUVSim(CPU(), Float64, p3, [inc[1], inc[1]]; h = 1.0)   # 3D: one incidence per run
end

if tier_on(:full)
    @testset "EUV FDTD (full): planar convergence, yee2 2nd order, compact4 4th order, Float32 = Float64" begin
        incs = [EU.Incidence(6.0, 0.0, 1, 0), EU.Incidence(0.0, 0.0, 0, 1)]
        full = EU.euv_problem(Lx = 3.0, absorber_bg = EU.N_TaBN^2)
        refs = [EU.stack_reflection(full, i) for i in incs]
        err(res) = maximum(max(abs(res[(j, 0, 0)][1] - refs[j].rs), abs(res[(j, 0, 0)][2] - refs[j].rp)) for j in 1:2)
        for sch in (:yee2, :compact4)
            e = [err(EU.solve_euv(CPU(), Float64, full, incs; h = h, scheme = sch, tol = 1e-9, maxper = 300)[1]) for h in (1.0, 0.5)]
            @test log2(e[1] / e[2]) > (sch == :yee2 ? 1.8 : 3.5)  # measured 1.99, 3.88
        end
        r64, _ = EU.solve_euv(CPU(), Float64, full, incs; h = 1.0, scheme = :compact4, tol = 1e-9, maxper = 300)
        r32, _ = EU.solve_euv(CPU(), Float32, full, incs; h = 1.0, scheme = :compact4, tol = 3e-7, maxper = 300)
        @test maximum(abs(r64[k][i] - r32[k][i]) for k in keys(r64), i in 1:2) < 1e-5
    end
    @testset "EUV FDTD (full): 3D contact (16 nm in a 32 nm TaBN cell) vs Li-factorised RCWA, conical incidence" begin
        addon("rcwa.jl"); RC = Main.RCWA; k0 = 2π / 13.5; L = 32.0
        cell = RC.MaskCell(L, L, EU.N_TaBN^2, [RC.Rect(8.0, 24.0, 8.0, 24.0, 1.0 + 0im)], 2)
        prob = EU.euv_problem(Lx = L, Ly = L, absorber_bg = EU.N_TaBN^2, shapes = Tuple{EU.Rect,ComplexF64}[(EU.Rect(8.0, 24.0, 8.0, 24.0), 1.0 + 0im)])
        st = RC.UniformStack(vcat([EU.N_Ru^2], first.(prob.ml)), vcat([2.5], last.(prob.ml)), prob.eps_sub)
        inc = RC.Incidence(k0 * 0.05775, k0 * 0.14578)
        function rc(M)
            o = RC.orders_rect(M); b0 = RC.solve_reflection(RC.layer_matrices(cell, o), o, cell, st, 60.0, k0, inc)
            _, rs, rp, _ = RC.reflected_fields(b0, o, cell, inc, k0)
            Dict((p, o.G[i, 1], o.G[i, 2]) => (rs[p, i], rp[p, i]) for p in 1:2 for i in 1:length(o))
        end
        a, b = rc(8), rc(11)
        @test_throws "diverges" EU.solve_euv(CPU(), Float64, euv_lines(136.0; Ly = 4.0), [EU.inc_s(sind(6), 0.0, 0, 1)]; h = 1.0, method = :march, relax = 1.0, maxper = 90)   # 3D path
        for pol in 1:2
            r, s = EU.solve_euv(CPU(), Float64, prob, [EU.inc_s(0.05775, 0.14578, pol == 1 ? 1 : 0, pol == 2 ? 1 : 0)]; h = 1.0, tol = 1e-4)
            @test s.info[:converged] && length(r) > 15
            @test maximum(maximum(abs.(r[(1, m, n)] .- b[(pol, m, n)])) for (_, m, n) in keys(r)) < 8e-4     # measured 3.3e-4 (s)
            @test maximum(maximum(abs.(a[(pol, m, n)] .- b[(pol, m, n)])) for (_, m, n) in keys(r)) < 1e-4   # the reference is converged
        end
    end
    @testset "EUV FDTD (full): 1D L/S ls64_11 at normal incidence vs Li-factorised RCWA M320" begin
        root = joinpath(TEST_ROOT, "fixtures", "euv_bench")      # tracked subset of euv_bench/
        reff = joinpath(root, "refs", "conv__ls64_11__li_analytic__M320.txt")
        if isfile(reff)
            spec = EU.read_json(joinpath(root, "spec.json")); k0 = 2π / spec["wavelength"]
            prob = EU.spec_problem(spec, "ls64_11")
            incs = [EU.inc_s(0.0, 0.0, 1, 0), EU.inc_s(0.0, 0.0, 0, 1)]
            res, _ = EU.solve_euv(CPU(), Float64, prob, incs; h = 1.0, scheme = :compact4, tol = 1e-8, maxper = 400)
            dmax = 0.0; n = 0
            for ln in eachline(reff)
                startswith(ln, "#") && continue
                f = split(ln); length(f) < 10 && continue
                ib, pol, m, _ = parse.(Int, f[1:4]); ib == 1 || continue
                v = parse.(Float64, f[5:8]); kx = 2π * m / prob.Lx
                k0^2 - kx^2 > 0 || continue
                rr = EU.rsp_from_Et(complex(v[1], v[2]), complex(v[3], v[4]), kx, 0.0, k0)
                rf = res[(pol, m, 0)]
                dmax = max(dmax, hypot(abs(rf[1] - rr[1]), abs(rf[2] - rr[2]))); n += 1
            end
            @test n > 10
            @test dmax < 1.5e-3                                  # results/euv_fdtd/accuracy.txt: 9.3e-4 (all 6 incidences); box average 4.4e-3
        else
            @test_skip "euv_bench/refs not present"
        end
    end
end

tier_on(:gpu) && @eval Main using CUDA        # separate top-level statement (world age)
if tier_on(:gpu)
    @testset "EUV FDTD (gpu): the spec line cases, 6 incidences x s,p, against Li RCWA: 1.5e-3 at h = 1, 2e-4 at h = 0.5" begin
        addon("rcwa.jl"); RC = Main.RCWA; spec = EU.read_json(joinpath(TEST_ROOT, "fixtures", "euv_bench", "spec.json")); k0 = 2π / 13.5
        S = [EU.spec_sines(spec, nm)[1][1] for nm in ("N", "Y6", "X6", "Y5355", "C033", "C055")]; incs = [EU.inc_s(s[1], s[2], q == 1 ? 1 : 0, q == 2 ? 1 : 0) for s in S for q in 1:2]
        for case in ("ls64_11", "ls64_13", "ls88_11", "ls88_13", "ls128_11", "ls128_13")
            p = EU.spec_problem(spec, case); (r0, e0) = only(p.layers[1].shapes); o = RC.orders_1d(120)
            cell = RC.MaskCell(p.Lx, p.Lx, p.layers[1].bg, [RC.Rect(r0.x0, r0.x1, 0.0, p.Lx, e0)], 1); us = RC.UniformStack(vcat([EU.N_Ru^2], first.(p.ml)), vcat([2.5], last.(p.ml)), p.eps_sub); LM = RC.layer_matrices(cell, o)
            R = Dict{Tuple{Int,Int,Int},NTuple{2,ComplexF64}}()
            for (a, s) in enumerate(S)
                ic = RC.Incidence(k0 * s[1], k0 * s[2]); _, rs, rp, _ = RC.reflected_fields(RC.solve_reflection_1d(LM, o, cell, us, 60.0, k0, ic), o, cell, ic, k0)
                for q in 1:2, i in 1:length(o); R[(2(a - 1) + q, o.G[i, 1], 0)] = (rs[q, i], rp[q, i]); end
            end
            for (h, lim) in ((1.0, 1.5e-3), (0.5, 2e-4))
                r, st = EU.solve_euv(Main.CUDABackend(), Float32, p, incs; h, tol = 3e-5)
                @test st.info[:converged] && maximum(maximum(abs.(v .- R[k])) for (k, v) in r) < lim     # measured 9e-4 to 1.3e-3, 6e-5 to 1.6e-4
            end
        end
    end
    @testset "EUV FDTD (gpu): recomputed orders equal the stored tables" begin
        spec = EU.read_json(joinpath(TEST_ROOT, "fixtures", "euv_bench", "spec.json"))
        for (c, f, jobs) in (("ls64_11", "ls64_11__h1.0_npml24.txt", [(i, q) for i in ("N", "Y6", "X6", "Y5355", "C033", "C055") for q in 1:2]), ("ls88_13", "ls88_13__h0.5_npml48.txt", [(i, q) for i in ("N", "C055") for q in 1:2]),
                             ("ch128", "ch128__h1.0_npml24.txt", [("C033", 1)]))
            T = euv_table(f); d3 = c == "ch128"; h = occursin("h0.5", f) ? 0.5 : 1.0; I = [(s = EU.spec_sines(spec, i)[1][1]; EU.inc_s(s[1], s[2], q == 1 ? 1 : 0, q == 2 ? 1 : 0)) for (i, q) in jobs]
            r, st = EU.solve_euv(Main.CUDABackend(), d3 ? Float32 : Float64, EU.spec_problem(spec, c), I; h, npml = occursin("npml48", f) ? 48 : 24, tol = d3 ? 1e-4 : 1e-5)
            d = [maximum(abs.(v .- T[(jobs[k[1]]..., k[2], k[3])][1:2])) for (k, v) in r if haskey(T, (jobs[k[1]]..., k[2], k[3]))]
            @test st.info[:converged] && length(d) == count(k -> (k[1], k[2]) in jobs, keys(T)) && maximum(d) < (d3 ? 1e-4 : 1e-5)
        end
    end
end
