# Core regression tests: src/vacuumqed.jl (planar Lifshitz / Green's-function engine, module VacuumQED) and
# src/vacuumcell.jl (HADAMARD port, module VacuumCell).  References: results/vacuumqed/{validation,port_validation,
# materials_check,qei,torque}.txt (scripts/80_vacuum_spdc.jl) and the README "Vacuum QED / SPDC" findings.
# Units: hbar = c = 1, lengths um, stresses um^-4 (x HBARC_J_UM4 -> J/m^3 = Pa).
using LinearAlgebra, Test
addon("vacuumqed.jl"); addon("vacuumcell.jl")
const VQ = Main.VacuumQED
const VCm = Main.VacuumCell

vac_bmc0(a) = π^2 / (720a^4)                      # Brown–Maclay T = c0 diag(-1, 1, 1, -3)
vac_bmP(a) = -π^2 / (240a^4)
vac_T(g, z; kw...) = VQ.stress_tensor(VQ.correlators(g, z; kw...)...)

@testset "Brown–Maclay PEC|PEC: T = π²/(720a⁴) diag(-1,1,1,-3), uniform in z, a⁻⁴ scaling" begin
    # validation.txt (1): max |T/c0 - BM| = 7e-10 over z/a in [0.02, 0.98]
    for a in (0.1, 1.0), za in (0.1, 0.3, 0.5, 0.8)
        T = vac_T(VQ.Planar(VQ.PEC(), VQ.PEC(), a), za * a) ./ vac_bmc0(a)
        @test maximum(abs, T .- Diagonal([-1.0, 1, 1, -3])) < 1e-9
    end
    # round-trip pressure formula (independent code path) equals -π²/(240a⁴)
    @test VQ.casimir_pressure(VQ.Planar(VQ.PEC(), VQ.PEC(), 0.1)) / vac_bmP(0.1) ≈ 1 rtol = 1e-10
    # SI value: |ρ| = 4.3338 J/m³, |P| = 13.0013 Pa at 100 nm (gui/test/t_vacuum.jl, port_validation.txt (1))
    @test -vac_bmc0(0.1) * VQ.HBARC_J_UM4 ≈ -4.333753 rtol = 1e-6
    @test vac_bmP(0.1) * VQ.HBARC_J_UM4 ≈ -13.00126 rtol = 1e-5
end

@testset "Boyer PEC|PMC = -7/8 Brown–Maclay (repulsive); PMC|PMC = Brown–Maclay" begin
    a = 0.1
    Tb = vac_T(VQ.Planar(VQ.PEC(), VQ.PMC(), a), 0.3a) ./ vac_bmc0(a)
    @test maximum(abs, Tb .- (-7 / 8) .* Diagonal([-1.0, 1, 1, -3])) < 1e-10
    @test Tb[4, 4] > 0                                           # repulsive
    @test VQ.casimir_pressure(VQ.Planar(VQ.PEC(), VQ.PMC(), a)) / vac_bmP(a) ≈ -7 / 8 rtol = 1e-10
    Tm = vac_T(VQ.Planar(VQ.PMC(), VQ.PMC(), a), 0.3a) ./ vac_bmc0(a)
    @test maximum(abs, Tm .- Diagonal([-1.0, 1, 1, -3])) < 1e-9
end

@testset "single PEC plate: <E²> = -<B²> = 3/(16π² z⁴); half-space ρ = 0 (validation.txt (5))" begin
    for z in (0.05, 0.1, 0.4)
        EE, BB, EB = VQ.correlators(VQ.Planar(VQ.PEC()), z)
        @test tr(EE) * 16π^2 * z^4 / 3 ≈ 1 rtol = 1e-10
        @test tr(BB) * 16π^2 * z^4 / 3 ≈ -1 rtol = 1e-10
        T = VQ.stress_tensor(EE, BB, EB)
        @test maximum(abs, T) * z^4 < 1e-10                     # T_μν = 0 outside a perfect mirror
    end
end

@testset "Lifshitz → ideal-conductor limit and plasma asymptotics" begin
    a = 0.1
    η(m) = VQ.casimir_pressure(VQ.Planar(VQ.Side(m), VQ.Side(m), a)) / vac_bmP(a)
    ηs = [η(VQ.nondispersive(e)) for e in (10.0, 1e3, 1e5, 1e7)]
    @test all(0 .< ηs .< 1) && issorted(ηs)
    @test abs(ηs[end] - 1) < 1e-2                                # slow ε^{-1/2} approach (gui t_vacuum: 0.9948)
    # plasma model, d = 1/ωp: P/P_PEC = 1 - (16/3) d/a + 24 (d/a)² + O((d/a)³) (Bordag et al.; validation.txt (3))
    for ωpa in (200.0, 1000.0)
        x = 1 / ωpa
        @test abs(η(VQ.plasma(ωpa / a)) - (1 - 16x / 3 + 24x^2)) < 100x^3   # observed -87 x³
    end
    # dielectric limit η(ε) is the known Lifshitz number for ε = 4 (validation.txt (4): P = -54.3739725 um^-4)
    @test VQ.casimir_pressure(VQ.Planar(VQ.nondispersive(4.0), VQ.nondispersive(4.0), a)) ≈ -54.3739725 rtol = 1e-8
end

@testset "T_μν in the gap: P(z) flat and = round-trip Lifshitz P; traceless; invariants flags (eps 4, Au)" begin
    a = 0.1
    for (g, Pref) in ((VQ.Planar(VQ.nondispersive(4.0), VQ.nondispersive(4.0), a), -54.3739725),
                      (VQ.Planar(VQ.au_drude(), VQ.au_drude(), a), nothing))
        Pr = VQ.casimir_pressure(g)
        nodes = VQ.quad_nodes(g, 0.2a)
        for za in (0.2, 0.75)
            v = VQ.vacuum_invariants(g, za * a)
            @test v.P / Pr ≈ 1 rtol = 1e-8                       # validation.txt (4): rel diff 5e-15 (eps4)
            @test abs(v.trace) < 1e-9 * abs(v.ρ) + 1e-9 * abs(Pr)
            @test v.flags.nec_tangential && v.flags.three_rho_P && v.flags.dPdz && v.flags.T0i
            @test v.P1 ≈ v.P2 rtol = 1e-12                       # isotropic in plane
            @test v.ρ > 0                                         # dielectric/metal gap: ρ > 0 near walls
            # flags / null projections recomputed from the returned tensor
            T = v.Tmunu
            @test collect(v.Tkk) ≈ [T[1, 1] + T[i, i] + s * 2T[1, i] for i in 2:3 for s in (-1, 1)] rtol = 1e-12 atol = 1e-14 * v.scale
        end
        Pref === nothing || @test Pr ≈ Pref rtol = 1e-8
    end
end

@testset "Au Drude, Si, SiO2 η = P/P_PEC: VacuumQED round trip, VacuumCell TGTG / Green / Fresnel (HANDOFF numbers)" begin
    # port_validation.txt (2) targets: Au Drude 0.436577 (100 nm) / 0.877758 (1 um), Si 0.269823 / 0.303960,
    # SiO2 0.046883 / 0.067615, Au plasma 0.442448 / 0.893738
    η_vq(a) = VQ.casimir_pressure(VQ.Planar(VQ.au_drude(), VQ.au_drude(), a)) / vac_bmP(a)
    @test η_vq(0.1) ≈ 0.436577 atol = 3e-6
    @test η_vq(1.0) ≈ 0.877758 atol = 5e-5                       # VQ round trip 0.877726 (coarser ξ→0 Drude tail)
    for (m, t100, t1000) in ((VCm.gold_drude(), 0.436577, 0.877758), (VCm.silicon(), 0.269823, 0.303960),
                            (VCm.silica(), 0.046883, 0.067615), (VCm.gold_plasma(), 0.442448, 0.893738))
        cav = VCm.Cavity(VCm.Stack(m), VCm.Stack(m), 0.1)
        @test VCm.casimir_pressure(cav) / VCm.brown_maclay(0.1).P ≈ t100 atol = 2e-6
        @test VCm.lifshitz_pressure_fresnel(m.m, m.m, 0.1) / VCm.brown_maclay(0.1).P ≈ t100 atol = 3e-6
        if tier_on(:full)
            c1 = VCm.Cavity(VCm.Stack(m), VCm.Stack(m), 1.0)
            @test VCm.casimir_pressure(c1) / VCm.brown_maclay(1.0).P ≈ t1000 atol = 2e-6
        end
    end
    # VacuumCell Green T^zz at mid-gap (Au|Au, 100 nm): ρ = 30.043 J/m³, P = -5.6760 Pa (port_validation.txt (3))
    r = VCm.stress_tensor(VCm.Cavity(VCm.Stack(VCm.gold_drude()), VCm.Stack(VCm.gold_drude()), 0.1), [0.05])[1]
    golden("vacuum", "vc_auau_100nm_rho_mid_Jm3" => r.T[1, 1] * r.SI, "vc_auau_100nm_P_mid_Pa" => r.T[4, 4] * r.SI; rtol = 1e-6)
    @test r.T[1, 1] * r.SI ≈ 30.043 rtol = 1e-4
    @test r.T[4, 4] * r.SI ≈ -5.6760 rtol = 1e-4
    @test r.imag_residual < 1e-8
    golden("vacuum", "vq_auau_eta_100nm" => η_vq(0.1), "vq_eps4_P_100nm" =>
           VQ.casimir_pressure(VQ.Planar(VQ.nondispersive(4.0), VQ.nondispersive(4.0), 0.1)); rtol = 1e-9)
end

@testset "VacuumCell ideal plates and VacuumQED cross-check (single Au half-space ρ(z))" begin
    a = 0.1
    r = VCm.stress_tensor(VCm.Cavity(VCm.Stack(VCm.PEC()), VCm.Stack(VCm.PEC()), a), [0.3a, 0.5a])
    for x in r
        @test maximum(abs, x.T ./ vac_bmc0(a) .- Diagonal([-1.0, 1, 1, -3])) < 2e-8   # port_validation (1): 3.3e-9
    end
    @test VCm.brown_maclay(a).P == vac_bmP(a)
    # single Au half-space at z = 10 nm: ρ = 6.3328e3 (VacuumCell) vs 6.3329e3 J/m³ (VacuumQED) (port_validation (3))
    rc = VCm.stress_tensor(VCm.Interface(VCm.Stack(VCm.gold_drude())), [0.01])[1]
    vq = VQ.vacuum_invariants(VQ.Planar(VQ.Side(VQ.au_drude())), 0.01)
    @test rc.T[1, 1] * rc.SI ≈ 6.3328e3 rtol = 1e-4
    @test vq.ρ * VQ.HBARC_J_UM4 ≈ rc.T[1, 1] * rc.SI rtol = 1e-4
    @test vq.ρ > 0 && vq.flags.rho_nonneg && abs(vq.P) < 1e-8 * vq.ρ   # no normal force on an isolated surface
end

@testset "reflection: Berreman 4x4 == Fresnel/Airy (isotropic stacks); upper-side mirror; uniaxial axis rotation" begin
    side = VQ.Side([(VQ.nondispersive(4.0), 0.05), (VQ.Iso(VQ.si_eps, "Si"), 0.02)], VQ.au_drude())
    err = 0.0
    for ξ in (0.3, 3.0, 20.0), k in (0.0, 1.0, 15.0), φ in (0.0, 0.7)
        R1 = VQ.reflection(side, ξ, k, φ); R2 = VQ.reflection(side, ξ, k, φ; force_berreman = true)
        err = max(err, maximum(abs, R1 .- R2))
    end
    @test err < 1e-12                                            # validation.txt (6): 6.7e-16
    # PEC/PMC limits
    @test VQ.reflection(VQ.Side(VQ.PEC()), 1.0, 2.0, 0.0) ≈ ComplexF64[-1 0; 0 1]
    @test VQ.reflection(VQ.Side(VQ.PMC()), 1.0, 2.0, 0.0) ≈ ComplexF64[1 0; 0 -1]
    # X-cut LN: rotating the optic axis by α together with k (φ → φ+α) leaves R unchanged (validation.txt (6): 2.8e-16)
    m0 = VQ.LN_medium(:x; φc = 0.0); m1 = VQ.LN_medium(:x; φc = 0.9)
    d = maximum(maximum(abs, VQ.reflection(VQ.Side(m0), 2.0, k, φ) .- VQ.reflection(VQ.Side(m1), 2.0, k, φ + 0.9))
                for k in (0.5, 4.0), φ in (0.1, 1.3))
    @test d < 1e-12
    # z-cut uniaxial with εo = εe is isotropic
    u = VQ.Uniaxial(ξ -> 3.0, ξ -> 3.0, :normal)
    @test VQ.reflection(VQ.Side(u), 1.5, 2.0, 0.3) ≈ VQ.reflection(VQ.Side(VQ.nondispersive(3.0)), 1.5, 2.0, 0.3) atol = 1e-12
end

@testset "anisotropic gap (X-cut LN | LN twisted 30°): P(z) flat, = round trip; Casimir energy rotation-invariant" begin
    a = 0.1
    # validation.txt (4) and torque.txt (Dec 16) were generated with the LEGACY factorised TO/LO phonon model (replaced
    # Dec 17 by Barker–Loudon oscillators): with phonons = :legacy and the script's quadrature QA they reproduce exactly.
    QA = VQ.Quad(h = 0.07, tmax = 3.4, nθ = 32, nφ = 16)        # scripts/80_vacuum_spdc.jl QA
    if tier_on(:full)
        gl = VQ.Planar(VQ.LN_medium(:x; phonons = :legacy), VQ.LN_medium(:x; φc = π / 6, phonons = :legacy), a)
        @test VQ.casimir_pressure(gl; quad = QA) ≈ -65.5784660 rtol = 1e-8
    end
    q = VQ.Quad(h = 0.1, nθ = 24, nφ = 8)
    g = VQ.Planar(VQ.LN_medium(:x), VQ.LN_medium(:x; φc = π / 6), a)
    Pr = VQ.casimir_pressure(g; quad = q)
    @test Pr ≈ -65.387 rtol = 1e-4                               # current (Barker–Loudon) model, default quadrature
    golden("vacuum", "vq_lnx_lnx30_P_100nm_coarse" => Pr; rtol = 1e-9)
    v = VQ.vacuum_invariants(g, 0.4a; quad = q)
    @test v.P / Pr ≈ 1 rtol = 1e-6
    @test v.flags.nec_tangential && v.flags.three_rho_P && v.flags.dPdz
    @test abs(v.trace) < 1e-8 * v.scale
    # torque.txt: E(0, 0.6) = E(α, α + 0.6) (only the relative twist matters).  α = one φ-grid step (2π/8) makes the
    # rotated quadrature identical, so equality is to round-off; a generic α agrees to the φ-trapezoid error (~1e-6).
    E1 = VQ.lifshitz_energy(VQ.Planar(VQ.LN_medium(:x; φc = 0.0), VQ.LN_medium(:x; φc = 0.6), a); quad = q)
    E2 = VQ.lifshitz_energy(VQ.Planar(VQ.LN_medium(:x; φc = π / 4), VQ.LN_medium(:x; φc = π / 4 + 0.6), a); quad = q)
    E3 = VQ.lifshitz_energy(VQ.Planar(VQ.LN_medium(:x; φc = 0.5), VQ.LN_medium(:x; φc = 1.1), a); quad = q)
    @test E1 ≈ E2 rtol = 1e-12
    @test E1 ≈ E3 rtol = 1e-5
    @test E1 < 0
    if tier_on(:full)
        El = VQ.lifshitz_energy(VQ.Planar(VQ.LN_medium(:x; φc = 0.0, phonons = :legacy), VQ.LN_medium(:x; φc = 0.6, phonons = :legacy), a))
        @test El ≈ -2.2988274720 rtol = 1e-6                     # torque.txt (legacy model)
    end
end

@testset "finite temperature: Matsubara PEC high-T limit P → -ζ(3) T/(4π a³)" begin
    a = 1.0; T = 1.5                                             # 2πTa ≈ 9.4: n ≥ 1 terms ~ e^{-2·9.4} negligible
    P = VQ.casimir_pressure(VQ.Planar(VQ.PEC(), VQ.PEC(), a); T = T)
    ζ3 = 1.2020569031595942
    @test P ≈ -ζ3 * T / (4π * a^3) rtol = 1e-5
    # low T → T = 0 result
    @test VQ.casimir_pressure(VQ.Planar(VQ.PEC(), VQ.PEC(), 0.1); T = 0.05) / vac_bmP(0.1) ≈ 1 rtol = 1e-4
end

@testset "worldline QEI (qei.txt): PEC|PEC ratio(L_max) = -7.595e-4, Boyer +6.646e-4" begin
    a = 0.1; Lmax = a
    for (g, ref) in ((VQ.Planar(VQ.PEC(), VQ.PEC(), a), -7.595e-4), (VQ.Planar(VQ.PEC(), VQ.PMC(), a), 6.646e-4))
        T = vac_T(g, a / 2)
        for η in (0.0, 3.0)
            q = VQ.qei_check(T, η, Lmax; n = 600)                 # Gauss n = 600 is converged (script: 4000)
            @test q.ratio ≈ ref rtol = 1e-3
            @test q.ratio >= -1
            @test q.Tuu ≈ T[1, 1] * cosh(η)^2 + T[2, 2] * sinh(η)^2 rtol = 1e-12
        end
    end
end

@testset "LiNbO3 models: Barker–Loudon LO interlaced, n(λ) vs Zelmon, phonon ε(0)" begin
    for ax in (:o, :e)
        TO = [t for (t, _, _) in VQ.LN_OSC[ax]]; LO = VQ.LN_LO(ax)
        @test all(isfinite, LO)
        @test all(TO .< LO) && all(LO[1:end-1] .< TO[2:end])    # interlacing → passive
        n_m, n_z = VQ.ln_index_check(ax, 1.55)
        @test abs(n_m - n_z) < 5e-3                              # UV + phonon model vs full Zelmon at 1550 nm
    end
    # materials_check.txt: eps(0) = 41.18 (o), 24.29 (e)
    @test real(VQ.LN_eps(:o, 1e-6im)) ≈ 41.18 atol = 0.01
    @test real(VQ.LN_eps(:e, 1e-6im)) ≈ 24.29 atol = 0.01
    # imaginary-axis model consistency (materials_check.txt): e ξ=1 → 5.321907343608
    @test real(VQ.LN_eps(:e, 1.0im)) ≈ 5.321907343608 rtol = 1e-11
    @test real(VQ.LN_eps(:o, 0.05im)) ≈ 34.828715473878 rtol = 1e-11
end

@testset "check_material: passive models pass; gain (f<0), acausal (γ<0), non-interlaced TO/LO flagged" begin
    @test VCm.check_material(VCm.silica()).ok
    tier_on(:full) && @test VCm.check_material(VCm.gold_drude()).ok       # materials_check.txt PASS (lossy KK: slow)
    # Barker–Loudon LN as DrudeLorentz (same construction as scripts/80 vq_ln_model)
    bl(ax) = VCm.DrudeLorentz(f = vcat([b for (b, _) in VQ.LN_UV[ax]], [S for (_, S, _) in VQ.LN_OSC[ax]]),
                              ω0 = vcat([2π / sqrt(c) for (_, c) in VQ.LN_UV[ax]], [VQ.cm2k(t) for (t, _, _) in VQ.LN_OSC[ax]]),
                              γ = vcat(zeros(2), [VQ.cm2k(G) for (_, _, G) in VQ.LN_OSC[ax]]))
    @test VCm.check_material(VCm.Uniaxial(bl(:o), bl(:e), [0.0, 1, 0])).ok
    # the VacuumCell model equals VacuumQED's LN_eps on the imaginary axis
    @test VCm.eps_scalar(bl(:e), 1.0) ≈ real(VQ.LN_eps(:e, 1.0im)) rtol = 1e-12
    leg = VCm.check_material(VCm.FactorizedTOLO([b for (b, _) in VQ.LN_UV[:e]], [c for (_, c) in VQ.LN_UV[:e]],
                                                VQ.LN_PH_LEGACY[:e][1], VQ.LN_PH_LEGACY[:e][2]))
    @test !leg.ok
    @test any(s -> occursin("negative oscillator strength", s) && occursin("331", s) && occursin("-0.195", s), leg.issues)
    gain = VCm.check_material(VCm.DrudeLorentz(f = [2.0, -0.5], ω0 = [VCm.ev2k(3.0), VCm.ev2k(1.0)], γ = [VCm.ev2k(0.1), VCm.ev2k(0.1)]))
    @test !gain.ok && gain.passive_real < 0
    @test gain.passive_real ≈ -4.953 rtol = 1e-3                 # materials_check.txt: min -4.953e+00
    acaus = VCm.check_material(VCm.DrudeLorentz(f = [2.0], ω0 = [VCm.ev2k(3.0)], γ = [-VCm.ev2k(0.1)]))
    @test !acaus.ok
    @test any(s -> occursin("γ < 0", s), acaus.issues)
    @test acaus.kk_relerr > 1                                    # materials_check.txt: KK mismatch 2.0
    @test !VCm.check_material(VCm.ConstantEps(0.5)).ok           # ε < 1 on the imaginary axis
    # a lossy passive model satisfies Kramers–Kronig numerically
    lossy = VCm.check_material(VCm.DrudeLorentz(ωp = VCm.ev2k(9.0), γp = VCm.ev2k(0.035), f = [3.0], ω0 = [VCm.ev2k(2.5)], γ = [VCm.ev2k(0.4)]))
    @test lossy.ok && lossy.kk_relerr < 1e-8
end

@testset "Hadamard point splitting: full − parametrix → coincidence as O(τ²) (port_validation (4))" begin
    a = 0.1; z = 0.3a
    cav = VCm.Cavity(VCm.Stack(VCm.gold_drude()), VCm.Stack(VCm.gold_drude()), a)
    c0 = tr(VCm.stress_tensor(cav, [z])[1].EE)
    @test c0 ≈ 1.19601403e4 rtol = 1e-6
    @test c0 ≈ tr(VQ.correlators(VQ.Planar(VQ.au_drude(), VQ.au_drude(), a), z)[1]) rtol = 1e-5
    devs = [(p = VCm.pointsplit_EE(cav, z, τ); tr(p.full - p.parametrix) / c0 - 1) for τ in (0.01, 0.005)]
    @test devs[1] ≈ -2.80e-2 rtol = 1e-2
    @test devs[2] ≈ -7.14e-3 rtol = 1e-2
    @test log2(devs[1] / devs[2]) ≈ 2 atol = 0.1
    # parametrix for a pure time split σ = τ²: H = (2τ² − σ) I/(π²σ³) = I/(π²τ⁴), trace 3/(π²τ⁴);
    # spatial split Δ ∥ x: tr = (2Δ² − 3Δ²)/(π²Δ⁶) = −1/(π²Δ⁴) (VacuumQED scattered_two_point free part, sign convention)
    H = VCm.hadamard_parametrix(0.01, [0.0, 0.0, 0.0])
    @test H ≈ I(3) ./ (π^2 * 0.01^4) rtol = 1e-12
    @test tr(VCm.hadamard_parametrix(0.0, [0.01, 0.0, 0.0])) ≈ -1 / (π^2 * 0.01^4) rtol = 1e-12
    @test_throws ErrorException VCm.hadamard_parametrix(0.0, [0.0, 0.0, 0.0])
end

@testset "bad inputs throw; determinism (repeat bit-identical, threaded == serial)" begin
    cav = VCm.Cavity(VCm.Stack(VCm.gold_drude()), VCm.Stack(VCm.silicon()), 0.1)
    @test_throws ErrorException VCm.stress_tensor(cav, [0.15])  # probe outside the gap
    @test_throws ErrorException VCm.casimir_energy(VCm.Interface(VCm.Stack(VCm.gold_drude())))
    q = VCm.Quad(nθ = 16, h = 0.12, nφ = 8)
    r1 = VCm.stress_tensor(cav, [0.03, 0.07]; quad = q)
    r2 = VCm.stress_tensor(cav, [0.03, 0.07]; quad = q)
    rs = VCm.stress_tensor(cav, [0.03, 0.07]; quad = q, threaded = false)
    @test all(r1[i].T == r2[i].T for i in 1:2)
    @test all(isapprox(r1[i].T, rs[i].T; rtol = 1e-12) for i in 1:2)
    g = VQ.Planar(VQ.au_drude(), VQ.Iso(VQ.si_eps, "Si"), 0.1)
    @test VQ.casimir_pressure(g) == VQ.casimir_pressure(g)
    # asymmetric gap: same pressure regardless of which side is "lower" (mirror symmetry of the engine)
    @test VQ.casimir_pressure(VQ.Planar(VQ.Iso(VQ.si_eps, "Si"), VQ.au_drude(), 0.1)) ≈ VQ.casimir_pressure(g) rtol = 1e-12
end
