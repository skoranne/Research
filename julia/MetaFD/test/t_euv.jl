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
    rv, _ = EU.solve_euv(CPU(), Float64, vac, incs; h = 1.0, scheme = :compact4, tol = 1e-10, maxper = 100)
    @test maximum(max(abs(v[1]), abs(v[2])) for v in values(rv)) < 2e-5
    # TaBN absorber + Ru + ML: |r - r_TMM| (summary.txt PLANAR STACK: 4.05e-4 at h = 0.5, O(h²) interface-limited;
    # measured 1.69e-3 (6° s) / 1.92e-3 (normal p) at h = 1)
    full = EU.euv_problem(Lx = 3.0, absorber_bg = EU.N_TaBN^2)
    refs = [EU.stack_reflection(full, i) for i in incs]
    res, st = EU.solve_euv(CPU(), Float64, full, incs; h = 1.0, scheme = :compact4, tol = 1e-9, maxper = 300)
    errs = [(r = res[(j, 0, 0)]; max(abs(r[1] - refs[j].rs), abs(r[2] - refs[j].rp))) for j in 1:2]
    @test all(errs .< 2.5e-3)
    @test all(errs .> 1e-4)                                      # (a too-good answer means the test is not testing)
    @test st.info[:periods] < 300                                # converged to tol
    r1 = res[(1, 0, 0)]
    @test abs(r1[2]) < 1e-12                                     # s in → no p out (planar, φ = 0)
    golden("euv", "fdtd_full_c4_h1_rs6_re" => real(r1[1]), "fdtd_full_c4_h1_rs6_im" => imag(r1[1]),
           "fdtd_full_c4_h1_rpN_re" => real(res[(2, 0, 0)][2]), "fdtd_full_c4_h1_rpN_im" => imag(res[(2, 0, 0)][2]); rtol = 1e-7)
    res2, _ = EU.solve_euv(CPU(), Float64, full, incs; h = 1.0, scheme = :compact4, tol = 1e-9, maxper = 300)
    @test all(res2[k] == res[k] for k in keys(res))             # repeat: bit-identical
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
    @testset "EUV FDTD (full): O(h²) planar convergence yee2/compact4, Float32 = Float64" begin
        incs = [EU.Incidence(6.0, 0.0, 1, 0), EU.Incidence(0.0, 0.0, 0, 1)]
        full = EU.euv_problem(Lx = 3.0, absorber_bg = EU.N_TaBN^2)
        refs = [EU.stack_reflection(full, i) for i in incs]
        err(res) = maximum(max(abs(res[(j, 0, 0)][1] - refs[j].rs), abs(res[(j, 0, 0)][2] - refs[j].rp)) for j in 1:2)
        for sch in (:yee2, :compact4)
            e = [err(EU.solve_euv(CPU(), Float64, full, incs; h = h, scheme = sch, tol = 1e-9, maxper = 300)[1]) for h in (1.0, 0.5)]
            @test log2(e[1] / e[2]) > 1.8                        # summary.txt: 1.99 (interface-limited)
        end
        r64, _ = EU.solve_euv(CPU(), Float64, full, incs; h = 1.0, scheme = :compact4, tol = 1e-9, maxper = 300)
        r32, _ = EU.solve_euv(CPU(), Float32, full, incs; h = 1.0, scheme = :compact4, tol = 3e-7, maxper = 300)
        @test maximum(abs(r64[k][i] - r32[k][i]) for k in keys(r64), i in 1:2) < 1e-5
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
            @test dmax < 6e-3                                    # summary.txt: compact4 h = 1 max|dr| 4.42e-3 (all 6 incidences)
        else
            @test_skip "euv_bench/refs not present"
        end
    end
end
