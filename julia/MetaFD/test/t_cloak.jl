# Core tests of src/cloak.jl (module Cloak): self-contained complex Bessel / Hankel functions against SpecialFunctions.jl,
# the multilayer cylinder series against Bohren & Huffman (src/gold.jl), the multilayer sphere against the closed-form BH
# sphere, the optical theorem and energy conservation, quasi-static limits, the published Alù & Engheta (2005) numbers, the
# ideal / reduced transformation-optics cloak (radial ODE), and Rakić Ag / Au against gold.jl and MEEP's materials.py.
addon("gold.jl")
addon("cloak.jl")
using .Cloak, SpecialFunctions
const CKM = Cloak

@testset "cloak: Bessel J, Y, H¹ (integer order, complex z) vs SpecialFunctions" begin
    zs = ComplexF64[0.01, 0.3, 2.404825557695773, 5 + 0.1im, 10, 30, 60, 0.5 + 3im, 1 - 5im, 3im, 0.2 + 0.01im, 25 + 2im, 0.8 + 0.6im]
    for z in zs
        J = besselj_seq(14, z); Y = bessely_seq(14, z)
        for n in 0:14
            @test isapprox(J[n+1], besselj(n, z); rtol = 2e-13, atol = 1e-300)
            @test isapprox(Y[n+1], bessely(n, z); rtol = 2e-12)
        end
    end
    # H¹ inside lossy / plasmonic layers (Im z > 1): integral representation, no J + iY cancellation
    for z in ComplexF64[0.5 + 1.2im, 2 + 8im, 3 + 20im, 30 + 5im, 0.1 + 2im, 6im, 12 + 0.5im, 0.3]
        H = hankel1_seq(12, z)
        for n in 0:12
            @test isapprox(H[n+1], hankelh1(n, z); rtol = 1e-13)
        end
    end
    # spherical j, h¹ (h¹_n = √(π/2z) H¹_{n+1/2})
    for z in ComplexF64[0.01, 0.4, 3.0, 12 + 0.2im, 2 + 8im, 0.5 + 2im, 40]
        j, _ = sph_jy_seq(10, z); hh = sph_h1_seq(10, z)
        for n in 0:10
            @test isapprox(j[n+1], sphericalbesselj(n, z); rtol = 1e-12, atol = 1e-300)
            @test isapprox(hh[n+1], sqrt(π / (2z)) * hankelh1(n + 0.5, z); rtol = 1e-12)
        end
    end
    # Wronskian J_{n+1} Y_n − J_n Y_{n+1} = 2/(π z)
    for z in ComplexF64[0.7, 7.5 + 0.3im, 20]
        J = besselj_seq(10, z); Y = bessely_seq(10, z)
        @test maximum(abs(J[n+2] * Y[n+1] - J[n+1] * Y[n+2] - 2 / (π * z)) * abs(z) for n in 0:9) < 1e-13
    end
end

@testset "cloak: Rakić Ag / Au (MEEP materials.py parameters)" begin
    rk = rakic_au()
    for λ in (0.4, 0.5, 0.6, 0.8, 1.2)
        @test rakic_eps("Au", λ) ≈ epsilon_lambda(rk, λ) rtol = 1e-12
    end
    # Ag at 500 nm and 600 nm (values of the Rakić LD fit; Johnson & Christy: −9.8+0.3i, −15.0+1.0i at these λ)
    @test rakic_eps("Ag", 0.5) ≈ -7.632398917126993 + 0.7306034111537689im rtol = 1e-12
    @test real(rakic_eps("Ag", 0.6)) < -12 && imag(rakic_eps("Ag", 0.6)) > 0
    @test material_eps("pec", 0.5) === :pec && material_eps(4.0, 1.0) == 4 + 0im
    E = 1.23984193 / 0.5
    @test material_eps(Dict("drude" => [1.0, 9.0, 0.0]), 0.5) ≈ 1 - (9 / E)^2 rtol = 1e-12
end

@testset "cloak: single cylinder = Bohren & Huffman (gold.jl), both polarisations; PEC closed form" begin
    for (eps, a, λ) in ((4.0 + 0.1im, 0.1, 0.5), (rakic_eps("Au", 0.6), 0.05, 0.6), (12.0 + 0im, 0.3, 0.7), (rakic_eps("Ag", 0.45), 0.04, 0.45))
        k0 = 2π / λ
        for (pol, f) in ((:TE, mie_cylinder_te), (:TM, mie_cylinder_tm))
            c = cyl_coeffs(k0, [CylLayer(a, eps)], pol; nmax = 25)
            x = cyl_cross(c, k0)
            Qe, Qs, Qa = f(eps, 1.0, a, λ; nmax = 25)
            @test x.ext / (2a) ≈ Qe rtol = 1e-11
            @test x.sca / (2a) ≈ Qs rtol = 1e-11
        end
    end
    # PEC: c_n = −J_n/H_n (TM), −J'_n/H'_n (TE)
    k0 = 2π; a = 0.13
    for pol in (:TM, :TE)
        c = cyl_coeffs(k0, [CylLayer(a, :pec)], pol; nmax = 8)
        for n in 0:8
            ref = pol === :TM ? -besselj(n, k0 * a) / hankelh1(n, k0 * a) :
                  -((besselj(n - 1, k0 * a) - besselj(n + 1, k0 * a)) / (hankelh1(n - 1, k0 * a) - hankelh1(n + 1, k0 * a)))
            @test c[n+1] ≈ ref rtol = 1e-12
        end
    end
    # PEC small-radius limits: TM σ → π²/(k (ln(ka/2)+γ)² + π²/4 ...) ; check the leading c_0 ≈ −1/(1 + (2i/π)(ln(ka/2)+γ))
    for ka in (1e-3, 1e-4)
        c = cyl_coeffs(1.0, [CylLayer(ka, :pec)], :TM; nmax = 2)
        @test c[1] ≈ -1 / (1 + (2im / π) * (log(ka / 2) + Base.MathConstants.eulergamma)) rtol = 1e-5
    end
end

@testset "cloak: identical layers, layer splitting, sheet Y = 0 are no-ops" begin
    k0 = 2π / 0.55
    for pol in (:TM, :TE), eps in (6.0 + 0.2im, rakic_eps("Ag", 0.55))
        c1 = cyl_coeffs(k0, [CylLayer(0.07, eps)], pol; nmax = 10)
        c2 = cyl_coeffs(k0, [CylLayer(0.03, eps), CylLayer(0.05, eps), CylLayer(0.07, eps)], pol; nmax = 10)
        c3 = cyl_coeffs(k0, [CylLayer(0.07, eps), CylLayer(0.09, 1.0)], pol; nmax = 10)
        @test maximum(abs.(c1 .- c2)) < 1e-12
        @test maximum(abs.(c1 .- c3)) < 1e-12
    end
end

@testset "cloak: optical theorem, energy conservation, far-field symmetry (cylinder)" begin
    cases = [([CylLayer(0.05, 4.0), CylLayer(0.0615, rakic_eps("Ag", 0.5))], 0.5, :TM),
             ([CylLayer(0.05, 4.0), CylLayer(0.0615, rakic_eps("Ag", 0.5))], 0.5, :TE),
             ([CylLayer(0.1, 10.0 + 0.5im), CylLayer(0.13, -3.0 + 0.2im), CylLayer(0.15, 2.0)], 0.9, :TM),
             ([CylLayer(0.08, :pec), CylLayer(0.12, 2.5 + 0.1im)], 0.6, :TE),
             ([CylLayer(0.1, 3.0; Ys = 1 / (-2.1im))], 0.7, :TM),
             ([CylLayer(0.1, 3.0), CylLayer(0.11, 1.0; Ys = 1 / (0.3 - 1.7im))], 0.7, :TE)]
    for (ly, λ, pol) in cases
        k0 = 2π / λ
        c = cyl_coeffs(k0, ly, pol)
        x = cyl_cross(c, k0)
        f = cyl_flux_check(k0, ly, pol, c; Rm = 1.4 * ly[end].r, nφ = 256)
        @test abs(f.ext - x.ext) <= 1e-10 * x.ext          # optical theorem (forward amplitude) vs Poynting flux
        @test abs(f.sca - x.sca) <= 1e-10 * x.sca
        @test x.abs >= -1e-12 * x.ext                       # passive
        ff = cyl_farfield(c, k0, [0.3, -0.3, 2.0, 2π - 2.0])
        @test ff[1] ≈ ff[2] rtol = 1e-12                    # mirror symmetry φ → −φ
        @test ff[3] ≈ ff[4] rtol = 1e-12
        # ∫ σ(φ) dφ / 2π = σ_sca
        φs = range(0, 2π, length = 513)[1:end-1]
        @test sum(cyl_farfield(c, k0, φs)) / length(φs) ≈ x.sca rtol = 1e-10
    end
    # lossless: σ_abs = 0 to round-off; also with a lossless (reactive) mantle sheet
    for ly in ([CylLayer(0.05, 4.0), CylLayer(0.06, -7.0)], [CylLayer(0.1, 3.0; Ys = 1 / (-0.9im))], [CylLayer(0.1, 3.0), CylLayer(0.11, 1.0; Ys = 1 / (1.3im))])
        for pol in (:TM, :TE)
            x = cyl_cross(cyl_coeffs(2π / 0.5, ly, pol), 2π / 0.5)
            @test abs(x.abs) < 1e-12 * x.sca
        end
    end
    # a resistive sheet absorbs
    x = cyl_cross(cyl_coeffs(2π, [CylLayer(0.1, 3.0; Ys = 1 / (0.5 + 0im))], :TM), 2π)
    @test x.abs > 1e-3 * x.ext
end

@testset "cloak: series convergence in N, host medium scaling" begin
    k0 = 2π / 0.5; ly = [CylLayer(0.2, 4.0 + 0.1im), CylLayer(0.26, rakic_eps("Ag", 0.5))]
    N0 = nmax_wiscombe(k0 * 0.26)
    s = [cyl_cross(cyl_coeffs(k0, ly, :TM; nmax = N), k0).sca for N in (2, N0, N0 + 10)]
    @test abs(s[2] - s[3]) < 1e-12 * s[3]
    @test abs(s[1] - s[3]) > 1e-6 * s[3]                     # truncation at N = 2 is visible (kR ≈ 3.3)
    # scaling: object in host ε_b equals the object with ε/ε_b in vacuum at k0 √ε_b
    eb = 1.77
    c1 = cyl_coeffs(k0, [CylLayer(0.1, 4.0)], :TM; eps_b = eb, nmax = 10)
    c2 = cyl_coeffs(k0 * sqrt(eb), [CylLayer(0.1, 4.0 / eb)], :TM; nmax = 10)
    @test maximum(abs.(c1 .- c2)) < 1e-12
    c1 = cyl_coeffs(k0, [CylLayer(0.1, 4.0)], :TE; eps_b = eb, nmax = 10)
    c2 = cyl_coeffs(k0 * sqrt(eb), [CylLayer(0.1, 4.0 / eb)], :TE; nmax = 10)
    @test maximum(abs.(c1 .- c2)) < 1e-12
end

@testset "cloak: quasi-static (Rayleigh) limits of the exact series" begin
    for x in (1e-2, 1e-3), eps in (3.0 + 0im, 10.0 + 0im, -6.0 + 0.1im)
        ly = [CylLayer(x, eps)]
        cT = cyl_coeffs(1.0, ly, :TM; nmax = 3); cE = cyl_coeffs(1.0, ly, :TE; nmax = 3)
        tol = 5 * x^2 * max(1, abs(eps))
        @test abs(cT[1] / qs_cyl_c(1.0, ly, :TM) - 1) < tol            # c_0 = i(π/4)(ka)²(ε−1)
        @test abs(cE[2] / qs_cyl_c(1.0, ly, :TE) - 1) < tol            # c_1 = i(π/4)(ka)²(ε−1)/(ε+1)
        @test cE[2] ≈ im * π / 4 * x^2 * (eps - 1) / (eps + 1) rtol = tol
    end
    # coated: the layered quasi-static coefficient
    x = 1e-3
    for pol in (:TM, :TE)
        ly = [CylLayer(0.6x, 4.0), CylLayer(x, -7.0 + 0.3im)]
        c = cyl_coeffs(1.0, ly, pol; nmax = 3)
        @test abs(c[pol === :TM ? 1 : 2] / qs_cyl_c(1.0, ly, pol) - 1) < 1e-4
    end
    # dielectric sphere Rayleigh: a_1 ≈ −(2i/3) x³ (ε−1)/(ε+2)  (BH 5.? with e^{−iωt})
    for x in (1e-2, 1e-3)
        a, b = sph_coeffs(1.0, [x], [3.0])
        @test a[1] ≈ -2im / 3 * x^3 * (3 - 1) / (3 + 2) rtol = 3x^2
        @test abs(b[1]) < 0.1 * abs(a[1]) * x
    end
end

@testset "cloak: multilayer sphere vs closed-form Bohren & Huffman sphere" begin
    ψ(n, z) = z * sphericalbesselj(n, z)
    ξ(n, z) = z * (sphericalbesselj(n, z) + im * sphericalbessely(n, z))
    dψ(n, z) = z * sphericalbesselj(n - 1, z) - n * sphericalbesselj(n, z)
    dξ(n, z) = ξ(n - 1, z) - n * ξ(n, z) / z
    for (eps, a, λ) in ((4.0 + 0.1im, 0.1, 0.5), (rakic_eps("Ag", 0.5), 0.05, 0.5), (10.0 + 0im, 0.2, 1.0))
        k0 = 2π / λ; x = k0 * a; m = sqrt(eps)
        A, B = sph_coeffs(k0, [a], [eps]; nmax = 10)
        A2, B2 = sph_coeffs(k0, [a / 3, 0.7a, a], [eps, eps, eps]; nmax = 10)
        for n in 1:10
            an = (m * ψ(n, m * x) * dψ(n, x) - ψ(n, x) * dψ(n, m * x)) / (m * ψ(n, m * x) * dξ(n, x) - ξ(n, x) * dψ(n, m * x))
            bn = (ψ(n, m * x) * dψ(n, x) - m * ψ(n, x) * dψ(n, m * x)) / (ψ(n, m * x) * dξ(n, x) - m * ξ(n, x) * dψ(n, m * x))
            @test A[n] ≈ an rtol = 1e-10 atol = 1e-300
            @test B[n] ≈ bn rtol = 1e-10 atol = 1e-300
            @test A2[n] ≈ an rtol = 1e-10 atol = 1e-300
        end
    end
    # lossless coated sphere: σ_abs = 0
    s = sph_cross(sph_coeffs(2π, [0.2, 0.226], [10.0, 0.1])..., 2π)
    @test abs(s.abs) < 1e-12 * s.sca
end

@testset "cloak: Alù & Engheta, PRE 72, 016623 (2005): quoted numbers" begin
    # eq. (9), "ε = 4ε0 ... εc = −3ε0 ... T_TM ≈ 0.61"
    @test round(qs_sph_shell_gamma(4, -3), digits = 2) == 0.61
    # "plasmonic particle (ε = −3ε0, a = λ0/10) coated with ε_c = 10ε0: T_TM ≈ 0.825 and a_c ≈ 1.21 a"
    @test abs(qs_sph_shell_gamma(-3, 10) - 0.825) < 1e-3        # 0.8245
    @test round(1 / qs_sph_shell_gamma(-3, 10), digits = 2) == 1.21
    # "V_2^TM = 0 ... expected for a_c ≈ 1.05 a" (anomalous-scattering resonance)
    @test round(1 / qs_sph_resonance_gamma(-3, 10; n = 2), digits = 2) == 1.05
    # Fig. 3: a_c = λ0/100: the full-wave σ minimum is "very close to" γ = 0.61; it moves down for a_c = λ0/10, λ0/5
    k0 = 2π
    γmin(ac) = (γs = range(0.3, 0.99, length = 1401); γs[argmin([sph_cross(sph_coeffs(k0, [γ * ac, ac], [4.0, -3.0])..., k0).sca for γ in γs])])
    g1, g2, g3 = γmin(0.01), γmin(0.1), γmin(0.2)
    @test abs(g1 - 0.6114) < 0.002
    @test g3 < g2 < g1
    # Figs. 8-9: ε = 10 sphere, a = λ0/5, ε_c = 0.1; with μ_c = 0.025 "U_1^TE = 0 at the same a_c/a = 1.12"
    a = 0.2
    rs = range(0.205, 0.26, length = 5501)
    b1 = [abs(sph_coeffs(k0, [a, r], [10.0, 0.1], [1.0, 0.025])[2][1]) for r in rs]
    @test round(rs[argmin(b1)] / a, digits = 2) == 1.12
    a1 = [abs(sph_coeffs(k0, [a, r], [10.0, 0.1])[1][1]) for r in rs]
    @test 1.11 < rs[argmin(a1)] / a < 1.14                  # c_1^TM = 0 near the Fig. 8 minimum
    # cylinder TE formula (eq. 10, n ≠ 0) and its TM dual
    @test qs_cyl_shell_gamma(4.0, -6.0, :TE)^2 ≈ (-6 - 1) * (-6 + 4) / ((-6 - 4) * (-6 + 1))
    @test qs_cyl_shell_gamma(4.0, -7.0, :TM)^2 ≈ (-7 - 1) / (-7 - 4)
    @test isnan(qs_cyl_shell_gamma(4.0, 2.0, :TM))         # ε_s > ε_b: no cancellation
end

@testset "cloak: quasi-static design formulas reproduce the exact optimum as ka → 0" begin
    for pol in (:TM, :TE)
        a = 1e-3; εc = 4.0; εs = -9.0
        γ = qs_cyl_shell_gamma(εc, εs, pol)
        b = a / γ
        cqs = cyl_coeffs(1.0, [CylLayer(a, εc), CylLayer(b, εs)], pol; nmax = 4)
        cb = cyl_coeffs(1.0, [CylLayer(a, εc)], pol; nmax = 4)
        n = pol === :TM ? 1 : 2
        @test abs(cqs[n]) < 1e-4 * abs(cb[n])                # cancelled up to the O((kb)²) full-wave correction
        @test qs_cyl_shell_eps(εc, γ, pol) ≈ εs rtol = 1e-10  # inverse formula
    end
    # mantle: X_s cancels the leading coefficient of a small cylinder (sheet at a_c = a and a_c = 1.2a)
    for pol in (:TM, :TE), acf in (1.0, 1.2)
        a = 1e-3; ε = 3.0; ac = acf * a
        X = qs_mantle_X(ε, a, ac, 1.0, pol)
        Y = CKM.ETA0 / (-im * X)                             # Z = −iX (e^{−iωt}), normalised Y = η0/Z
        ly = acf == 1 ? [CylLayer(a, ε; Ys = Y)] : [CylLayer(a, ε), CylLayer(ac, 1.0; Ys = Y)]
        c = cyl_coeffs(1.0, ly, pol; nmax = 4); cb = cyl_coeffs(1.0, [CylLayer(a, ε)], pol; nmax = 4)
        n = pol === :TM ? 1 : 2
        @test abs(c[n]) < 1e-4 * abs(cb[n])
        @test X > 0                                         # inductive for a dielectric (ε > 1)
    end
end

@testset "cloak: transformation-optics cylinder (radial ODE)" begin
    k0 = 2π / 0.15; R1 = 0.1; R2 = 0.2
    # ideal Pendry parameters: invisible (c_n → 0) for every order
    c = to_cyl_coeffs(k0, R1, R2; ideal = true, nsteps = 4000)
    cb = cyl_coeffs(k0, [CylLayer(R1, :pec)], :TM; nmax = length(c) - 1)
    @test maximum(abs, c) < 1e-6 * maximum(abs, cb)
    # reduced parameters (Schurig 2006): finite residual scattering, converged in the step count, lossless
    cr = to_cyl_coeffs(k0, R1, R2; nsteps = 4000); cr2 = to_cyl_coeffs(k0, R1, R2; nsteps = 8000)
    @test maximum(abs.(cr .- cr2)) < 1e-6
    xr = cyl_cross(cr, k0); xb = cyl_cross(cb, k0)
    @test abs(xr.abs) < 1e-6 * xr.sca
    @test 3 < 10log10(xb.sca / xr.sca) < 10                 # reduced cloak: partial reduction (impedance mismatch)
    # loss tangent 0.1 adds absorption
    xl = cyl_cross(to_cyl_coeffs(k0, R1, R2; loss = 0.1), k0)
    @test xl.abs > 0.05 * xl.ext
end
