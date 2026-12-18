# Dispersion models, units and laser sources of src/materials.jl.
# References: closed-form Lorentz / Drude / Debye / Etchegoin critical-point susceptibilities; Zelmon (1997)
# Sellmeier of LiNbO3; results/nonlinear1d/summary.txt (A, B) for n(1064), n(532), Lc and the Nd:YAG frequency.

@testset "materials: pole susceptibilities = closed forms (e^{-iωt})" begin
    ωs = [0.0, 0.3, 0.99, 1.7, 4.2]
    for ω in ωs
        de, w0, δ = 2.5, 1.3, 0.07
        @test susceptibility(lorentz(de, w0, δ), ω) ≈ de * w0^2 / (w0^2 - ω^2 - im * ω * δ) rtol = 1e-14
        ω == 0 && continue
        wp, γ = 9.0, 0.11
        @test susceptibility(drude(wp, γ), ω) ≈ -wp^2 / (ω^2 + im * ω * γ) rtol = 1e-14
        A, φ, Ω, Γ = 1.27, -0.6, 2.9, 0.35       # Etchegoin critical point
        cp = A * Ω * (cis(φ) / (Ω - ω - im * Γ) + cis(-φ) / (Ω + ω + im * Γ))
        @test susceptibility(critical_point(A, φ, Ω, Γ), ω) ≈ cp rtol = 1e-13
        τ = 0.8
        @test susceptibility(Debye(3.0, τ), ω) ≈ 3.0 / (1 - im * ω * τ) rtol = 1e-14
    end
    m = Material(eps_inf = 2.0, poles = [lorentz(1.5, 2.0, 0.1), drude(3.0, 0.2)], debye = [Debye(4.0, 0.5)])
    ω = 1.234
    @test epsilon(m, ω) ≈ 2.0 + susceptibility(lorentz(1.5, 2.0, 0.1), ω) + susceptibility(drude(3.0, 0.2), ω) +
                          susceptibility(Debye(4.0, 0.5), ω) rtol = 1e-14
    @test epsilon_lambda(m, 0.8) == epsilon(m, 2π / 0.8)
    @test refindex(m, 0.8) ≈ sqrt(epsilon(m, 2π / 0.8))
    @test epsilon(Material(), 1.0) == 1.0 + 0im
    # limits: static (Lorentz + Debye strengths add), optical (→ eps_inf)
    ms = Material(eps_inf = 2.25, poles = [lorentz(3.0, 1.0, 0.05)], debye = [Debye(1.5, 2.0)])
    @test real(epsilon(ms, 0.0)) ≈ 2.25 + 3.0 + 1.5 rtol = 1e-14
    @test abs(epsilon(ms, 1e9) - 2.25) < 1e-8
end

@testset "materials: passivity (Im ε ≥ 0) and causality (poles in the lower half plane)" begin
    ωs = range(0.01, 20; length = 400)
    passive = [Material(poles = [lorentz(2.0, 3.0, 0.1)]), Material(poles = [drude(8.0, 0.05)]),
               Material(debye = [Debye(70.0, 5.0)]), water_debye(),
               Material(poles = [critical_point(1.0, 0.0, 2.6, 0.4)])]
    # (a critical point with φ ≠ 0 is not passive on its own at every ω, e.g. φ = -π/4 below: only the full Au fit is)
    @test any(imag(epsilon(Material(poles = [critical_point(1.0, -π / 4, 2.6, 0.4)]), ω)) < 0 for ω in ωs)
    for m in passive
        @test all(imag(epsilon(m, ω)) >= -1e-14 for ω in ωs)
    end
    # Pole2: b0 - i ω b1 - ω^2 = 0 -> roots must lie in Im ω <= 0 (causal response) when b1 >= 0
    for p in (lorentz(2.0, 3.0, 0.1), drude(8.0, 0.05), critical_point(1.0, -π / 4, 2.6, 0.4))
        r = (-im * p.b1 .+ [1, -1] .* sqrt(complex(-p.b1^2 + 4p.b0))) ./ 2
        @test all(abs.(r .^ 2 .+ im .* p.b1 .* r .- p.b0) .< 1e-12 .* (1 + p.b0))
        @test all(imag.(r) .<= 1e-15)
    end
    # negative: a gain pole (δ < 0) must show up as Im ε < 0 somewhere — the passivity check above fires
    gain = Material(poles = [lorentz(2.0, 3.0, -0.1)])
    @test any(imag(epsilon(gain, ω)) < 0 for ω in ωs)
    # lossless Lorentz is real off resonance
    @test imag(epsilon(Material(poles = [lorentz(2.0, 3.0)]), 1.0)) == 0
end

@testset "materials: LiNbO3 = Zelmon Sellmeier (lossless Lorentz poles), n(1064), n(532), Lc" begin
    LN = lithium_niobate(:e); LNo = lithium_niobate(:o)
    for λ in (0.45, 0.532, 0.8, 1.064, 1.55, 3.0)
        @test real(refindex(LN, λ)) ≈ sellmeier_LN(λ, :e) rtol = 1e-12
        @test real(refindex(LNo, λ)) ≈ sellmeier_LN(λ, :o) rtol = 1e-12
        @test imag(refindex(LN, λ)) == 0
    end
    n1 = real(refindex(LN, 1.064)); n2 = real(refindex(LN, 0.532))
    # results/nonlinear1d/summary.txt B: n(1064) = 2.15554, n(532) = 2.23357, Lc = 3.4089 um
    @test n1 ≈ 2.15554 atol = 6e-6
    @test n2 ≈ 2.23357 atol = 6e-6
    @test 1.064 / (4 * (n2 - n1)) ≈ 3.4089 atol = 6e-5
    @test sellmeier_LN(1.064, :o) > sellmeier_LN(1.064, :e)        # LN is negative uniaxial
    @test LNo.chi2 == 0 && LN.chi2 ≈ chi2_norm(Units(), 25.0)
    golden("materials", "n_LN_e_1064" => n1, "n_LN_e_532" => n2, "n_LN_o_1550" => sellmeier_LN(1.55, :o); rtol = 1e-12)
end

@testset "materials: SI units, χ2/χ3 normalisation, field from intensity" begin
    u = Units()
    @test time_unit(u) ≈ 1e-6 / 299_792_458.0 rtol = 1e-15
    f = freq_norm(u, 1064.0)
    @test f ≈ 1 / 1.064 rtol = 1e-14
    @test f / time_unit(u) / 1e12 ≈ 281.8 atol = 0.05               # summary A: 281.8 THz
    # I = n |E|^2 / (2 η0)
    for (I, n) in ((1e9, 1.0), (3e10, 2.2))
        E = field_from_intensity(I, n)
        @test n * E^2 / (2 * 376.730313668) ≈ I * 1e4 rtol = 1e-13
    end
    @test field_from_intensity(1e9, 1.0) ≈ 8.680e7 rtol = 1e-3       # 1 GW/cm^2 in vacuum -> 0.0868 V/nm
    @test chi2_norm(u, 25.0) ≈ 0.05 rtol = 1e-14                    # 2 d33 * 1 V/nm
    # n2 = 3 chi3_SI / (4 n^2 eps0 c)
    n2 = 1.8e-19; n = 2.14
    χ3SI = chi3_norm(u, n2, n) / u.Eu^2
    @test 3χ3SI / (4n^2 * 8.8541878128e-12 * 299_792_458.0) ≈ n2 rtol = 1e-13
    @test chi3_norm(Units(Eu = 2e9), n2, n) ≈ 4chi3_norm(u, n2, n) rtol = 1e-14
end

@testset "materials: laser sources (envelope FWHM, CW ramp, carrier)" begin
    u = Units()
    tu = time_unit(u) * 1e15
    fwhm_of(s) = begin
        ts = range(s.t0 - 6s.T, s.t0 + 6s.T; length = 200001)
        I = [envelope(s, t)^2 for t in ts]
        above = ts[I .>= 0.5]
        (last(above) - first(above)) * tu
    end
    for kind in (:gauss, :sech2), fw in (60.0, 100.0)
        s = LaserSource(u, LASERS[:NdYAG]; kind = kind, fwhm_fs = fw)
        @test fwhm_of(s) ≈ fw rtol = 2e-4                           # intensity FWHM (sech2 constant 1.7627)
        @test envelope(s, s.t0) ≈ 1
    end
    s = LaserSource(u, LASERS[:Er]; kind = :cw, ramp_periods = 10, I_Wcm2 = 1e9, n = 2.0)
    @test s.f ≈ 1 / 1.55
    @test s.E0 ≈ field_from_intensity(1e9, 2.0) / u.Eu
    @test envelope(s, 0.0) < 3e-3
    @test envelope(s, 6s.T) ≈ 1 atol = 1e-6
    @test waveform(s, 5s.T + 0.25 / s.f) ≈ s.E0 * envelope(s, 5s.T + 0.25 / s.f) rtol = 1e-12   # sin peak
    @test LASERS[:NdYAG_SHG].λnm * 2 == LASERS[:NdYAG].λnm
end
