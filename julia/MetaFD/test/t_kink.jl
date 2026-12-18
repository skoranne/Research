# Travelling-wave (kink) ODE of src/kink.jl. References: results/kink/summary.txt (scripts/01_kink_ode.jl), README
# "Derivation" (BP v = 0.654654, LP v = 0.661783 for the corrected model; first integral I = D^2 W^2 - 2∫D N0),
# xpp/cases/*.ode (aut_optics.ode as written) and xpp/kink_corrected.ode.

"classic RK4 for the rescaled kink system u = (E, W) at speed v"
function kink_rk4(k::RescaledKink, v, u0, ξend; dξ = 1e-3)
    u = collect(Float64, u0); du = similar(u)
    f(x) = (kink_rhs!(du, x, v, 0.0, k); copy(du))
    for _ in 1:round(Int, ξend / dξ)
        k1 = f(u); k2 = f(u .+ dξ / 2 .* k1); k3 = f(u .+ dξ / 2 .* k2); k4 = f(u .+ dξ .* k3)
        u .+= dξ / 6 .* (k1 .+ 2k2 .+ 2k3 .+ k4)
    end
    u
end
"first integral of the corrected planar system: I = D^2 W^2 - 2 ∫_0^E D(e) N0(e) de (4-point Gauss, exact here)"
function kink_first_integral(k::RescaledKink, v, E, W)
    D(e) = MetaFD.denom(k, e, v); N0(e) = MetaFD.numer(k, e, 0.0, v)
    xg = [-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526]
    wg = [0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538]
    integ = sum(wg[q] * D(E / 2 * (1 + xg[q])) * N0(E / 2 * (1 + xg[q])) for q in 1:4) * E / 2
    D(E)^2 * W^2 - 2integ
end

@testset "kink: RHS = XPPAUT model files (aut_optics.ode as written, kink_corrected.ode)" begin
    kode = RescaledKink(:ode); kc = RescaledKink(:corrected)
    b = 0.5163977794943222; s = 7 / 3                     # xpp/kink_corrected.ode parameters
    @test bcoef(KinkParams()) ≈ b rtol = 1e-15
    xode(E, W, v) = (2E * v^2 * W^2 + v^2 * W^2 - ((1 / v^2 - 2.33) * E - 0.58E^2 - E^3 / 3)) / (1 - v^2 - 0.58E - v^2 * E^2)
    xcor(E, W, v) = (2E * v^2 * W^2 + b * v^2 * W^2 - E * (1 / v^2 - s - (b / 2) * E - E^2 / 3)) / (1 - v^2 - b * v^2 * E - v^2 * E^2)
    du = zeros(2)
    for (E, W, v) in ((0.0, 0.01, 0.5659), (0.3, -0.2, 0.4), (-0.7, 0.5, 0.65), (1.1, 0.05, 0.6))
        kink_rhs!(du, [E, W], v, 0.0, kode); @test du[1] == W; @test du[2] ≈ xode(E, W, v) rtol = 1e-13
        kink_rhs!(du, [E, W], v, 0.0, kc); @test du[2] ≈ xcor(E, W, v) rtol = 1e-13
        f = kink_rhs(kc); du2 = zeros(2); f(du2, [E, W], v, 0.0); @test du2 == du
    end
    @test (kode.s, kode.cW, kode.cq, kode.cd0, kode.cdE, kode.cdE_v2) == (2.33, 1.0, 0.58, 0.0, 0.58, false)
    kp = RescaledKink(:paper)
    @test (kp.cW, kp.cq, kp.cd0, kp.cdE) == (1.0, b, b, 0.0)
    @test_throws ErrorException RescaledKink(:nonsense)
end

@testset "kink: bifurcation points BP / LP (closed form, summary values)" begin
    # results/kink/summary.txt "analytic bifurcation points"
    ref = Dict(:ode => (0.655122, 0.693759), :paper => (0.654654, 0.684653), :corrected => (0.654654, 0.661783))
    for (var, (bp, lp)) in ref
        k = RescaledKink(var)
        @test kink_bp(k) ≈ bp atol = 6e-7
        @test kink_lp(k) ≈ lp atol = 6e-7
    end
    kc = RescaledKink(:corrected)
    @test kink_bp(kc) ≈ sqrt(3 / 7) rtol = 1e-15                 # BP = sqrt(eps_inf / eps_s)
    golden("kink", "lp_corrected" => kink_lp(kc), "lp_ode" => kink_lp(RescaledKink(:ode)); rtol = 1e-12)
    # LP is the fold of the nonzero branch: 3 equilibria below, only E = 0 above, double root at LP
    lp = kink_lp(kc)
    @test length(kink_equilibria(kc, lp - 1e-4)) == 3
    @test length(kink_equilibria(kc, lp + 1e-4)) == 1
    e = kink_equilibria(kc, lp - 1e-10)
    @test abs(e[2] - e[3]) < 1e-3
    @test e[2] ≈ -0.38791 atol = 1e-3                            # summary: BifurcationKit LP at E = -0.38791
    # every equilibrium is a root of the numerator with W = 0
    for var in (:ode, :paper, :corrected), v in (0.4, 0.55, 0.6, 0.65)
        k = RescaledKink(var)
        for E in kink_equilibria(k, v)
            @test abs(MetaFD.numer(k, E, 0.0, v)) < 1e-12 * (1 + abs(E)^3)
        end
    end
end

@testset "kink: transcritical exchange at BP, centres and saddles (reversible system)" begin
    kc = RescaledKink(:corrected); bp = kink_bp(kc)
    @test kink_lambda2(kc, 0.0, bp - 0.01) < 0                      # E = 0 is a centre below BP
    @test kink_lambda2(kc, 0.0, bp + 0.003) > 0                     # and a saddle between BP and LP
    # λ^2 at E = 0 in closed form: -(1/v^2 - s) / (1 - v^2)
    for v in (0.5, 0.6, 0.66)
        @test kink_lambda2(kc, 0.0, v) ≈ -(1 / v^2 - kc.s) / (1 - v^2) rtol = 1e-7
    end
    # nonzero equilibria near BP have the opposite type (exchange of stability)
    v = bp - 0.01; eq = kink_equilibria(kc, v)
    Esmall = eq[argmin(abs.(eq[2:end])) + 1]
    @test kink_lambda2(kc, Esmall, v) > 0
end

@testset "kink: first integral (corrected model) and reversibility" begin
    kc = RescaledKink(:corrected)
    # results/kink/summary.txt: corrected cases c_v040 (0, 0.05), c_v060 (0, 0.10): I drift ≤ 4e-12 (Vern9)
    for (v, u0) in ((0.4, (0.0, 0.05)), (0.6, (0.0, 0.10)), (0.5659, (0.0, 0.01)))
        I0 = kink_first_integral(kc, v, u0...)
        ξs = tier_on(:full) ? 20.0 : 6.0
        u = kink_rk4(kc, v, u0, ξs)
        @test abs(kink_first_integral(kc, v, u...) - I0) < 1e-9 * abs(I0)
        # reversibility (ξ -> -ξ, W -> -W): integrate back from (E, -W) and land on (E0, -W0)
        ub = kink_rk4(kc, v, (u[1], -u[2]), ξs)
        @test abs(ub[1] - u0[1]) < 1e-10 && abs(ub[2] + u0[2]) < 1e-10
        # a closed orbit, not a spiral: E stays bounded by the energy level
        @test abs(u[1]) < 1
    end
    # the as-written aut_optics.ode has no such invariant (its W^2 coefficient is not -dD/dE): I drifts
    ko = RescaledKink(:ode); v = 0.4; u0 = (0.0, 0.3)
    I0 = kink_first_integral(ko, v, u0...); u = kink_rk4(ko, v, u0, 3.0)
    @test abs(kink_first_integral(ko, v, u...) - I0) > 1e-4 * abs(I0)
end

@testset "kink: dimensional RHS, Cases I-III, linear dispersion" begin
    p = KinkParams()
    @test omega0(p) ≈ sqrt(3.65^2 + 4.65^2)
    du = zeros(2)
    # linearisation of the dimensional RHS at E = 0 reproduces Case I: λ^2 = w0^2 (c^2/v^2 - eps_s)/(eps_inf v^2 - c^2)
    for v in (0.3, 0.5, 0.6, 0.7)
        δ = 1e-6
        kink_dim_rhs!(du, [δ, 0.0], v, 0.0, p); a = du[2]
        kink_dim_rhs!(du, [-δ, 0.0], v, 0.0, p); b = du[2]
        @test (a - b) / 2δ ≈ caseI(v, p) rtol = 1e-7
    end
    # literal formula at a generic point
    E, W, v = 0.2, -0.3, 0.55; c = p.c; β = p.beta; γ = p.gamma
    kink_dim_rhs!(du, [E, W], v, 0.0, p)
    @test du[2] ≈ (6γ * E * v^2 * W^2 + 2β * v^2 * W^2 - E * omega0(p)^2 * (c^2 / v^2 - p.eps_s - β * E - γ * E^2)) /
                  (c^2 - v^2 * (p.eps_inf + 2β * E + 3γ * E^2)) rtol = 1e-14
    # Case I: sign change at c/sqrt(eps_s) = 0.43644, pole at c/sqrt(eps_inf) = 2/3 (summary)
    @test sign(caseI(0.436, p)) != sign(caseI(0.437, p))
    @test 1 / sqrt(p.eps_s) ≈ 0.43644 atol = 6e-6
    @test abs(caseI(2 / 3 - 1e-9, p)) > 1e6
    # Case II (gnuplot form, sgn = -1): Re λ^2 changes sign at v = 0.4318335 (the paper's value; the summary's
    # "near 0.431837" is the grid-scan estimate of the same root)
    g(v) = real(caseII_III(v, -1, p))
    lo, hi = 0.425, 0.4364
    @test sign(g(lo)) != sign(g(hi))
    for _ in 1:60; mid = (lo + hi) / 2; sign(g(mid)) == sign(g(lo)) ? (lo = mid) : (hi = mid); end
    @test lo ≈ 0.4318335 atol = 1e-6
    @test imag(caseII_III(0.5, 1, p)) != 0                        # complex for v > c/sqrt(eps_s)
    # linear dispersion n^2(ω)
    @test refractive_index2(0.0) ≈ 2.25 + 5.5 rtol = 1e-15
    @test imag(refractive_index2(2.0)) == 0
    @test imag(refractive_index2(2.0; delta_a = 0.1)) > 0           # absorbing (e^{-iωt})
    @test abs(refractive_index2(3.65 - 1e-7)) > 1e5                 # resonance at omega_a
end
