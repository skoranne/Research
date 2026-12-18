# Superconducting-qubit physics (src/sqc.jl, add-on module SQC): transmon spectrum against Mathieu characteristic values,
# truncation convergence, Koch asymptotics, ng symmetry, an independent phase-grid solver, Ambegaokar–Baratoff numbers,
# CPW conformal mapping against the Hilberg closed form and exact identities, dispersive shift and ZZ against exact
# diagonalisation, coherence-limited gate error, and argument checks.
addon("sqc.jl")
const SQ = SQC

# Mathieu characteristic values from scipy.special.mathieu_a / mathieu_b (scipy 1.9.1, algorithm of Zhang & Jin,
# "Computation of Special Functions", Wiley 1996), generated 2026-12-17; a0(25) = −40.25677955 agrees with Abramowitz &
# Stegun Table 20.1. Rows: q => (a0, b2, a2, b4, a4) and (b1, a1, b3, a3) (even / odd orders, ascending at these q).
const MATHIEU_REF = Dict(
    0.5 => ((-0.1217655449410827, 3.979189215751357, 4.10090059556048, 16.008310459709477, 16.008364622723008),
            (0.4706543549338391, 1.4667668425160558, 9.013719838920395, 9.017606927797507)),
    2.5 => ((-2.153078342041735, 3.492474366738956, 5.613041084867152, 16.19483734691593, 16.227316187360714),
            (-2.0763315058287946, 2.4959307464469163, 9.185709970139655, 9.61214775765854)),
    5.0 => ((-5.800046020851508, 2.0994604454866654, 7.449109739529177, 16.648219937169777, 17.096581684366047),
            (-5.790080598637771, 1.8581875415477507, 9.2363277136937, 11.548832036343402)),
    12.5 => ((-18.18895075986362, -5.132998788903738, 6.617704883677807, 17.36733519814194, 23.41582096617853),
             (-18.18883622533831, -5.138248189709068, 6.717949306646842, 16.419745671111304)),
    25.0 => ((-40.25677954656679, -21.314860622249853, -3.5221647271582945, 12.986489952742462, 27.80524058092844),
             (-40.25677898468416, -21.314899690665726, -3.520941526621369, 12.964079444326467)),
    50.0 => ((-86.11253852864917, -58.86740299150406, -32.717761708883046, -7.744936375464172, 15.945233593019662),
             (-86.11253852840724, -58.8674030163807, -32.71776051165037, -7.744972017321308)))

@testset "sqc: charge-basis spectrum == Mathieu characteristic values (scipy / A&S), 1e-9" begin
    # E = EC·a with q = −EJ/(2EC); ng = 0 → even orders (a0, b2, a2, b4, a4), ng = 1/2 → odd orders (sorted), at |q|
    EC = 1.0
    for (q, (ev, od)) in MATHIEU_REF
        EJ = 2q * EC
        E0 = SQ.levels(EJ, EC; ng = 0.0, nlev = 5)
        @test maximum(abs.(E0 ./ EC .- collect(ev))) < 1e-9
        Eh = SQ.levels(EJ, EC; ng = 0.5, nlev = 4)
        @test maximum(abs.(Eh ./ EC .- sort(collect(od)))) < 1e-9
    end
    # the continued-fraction characteristic value (no matrix truncation) at arbitrary ng
    for (EJ, EC, ng) in ((13.44, 0.2585, 0.0), (13.44, 0.2585, 0.3), (1.0, 1.0, 0.17), (50.0, 1.0, 0.45), (0.2, 1.0, 0.8))
        E = SQ.levels(EJ, EC; ng, nlev = 4)
        for m in 0:3
            @test abs(SQ.mathieu_level(EJ, EC, ng, m) - E[m+1]) < 1e-9 * max(1, EC)
        end
    end
end

@testset "sqc: truncation convergence in the charge cutoff N" begin
    EJ, EC = 13.44, 0.2585
    ref = SQ.levels(EJ, EC; N = 80, nlev = 4)
    errs = [maximum(abs.(SQ.levels(EJ, EC; N, nlev = 4) .- ref)) for N in 3:12]
    @test errs[1] > 1e-3                                  # N = 3 is visibly truncated
    @test all(errs[i+1] <= errs[i] * 1.0001 + 1e-15 for i in 1:length(errs)-1)   # monotone
    @test errs[end] < 1e-12                               # super-exponential: converged by N = 12
    @test maximum(abs.(SQ.levels(EJ, EC; nlev = 4) .- ref)) < 1e-12   # the default cutoff
    @test SQ.default_N(EJ, EC) >= 12
end

@testset "sqc: Koch asymptotics for EJ/EC ≫ 1" begin
    EC = 1.0
    rs = [50, 100, 200, 400, 800]
    df = [abs(SQ.spectrum(r * EC, EC).f01 - (sqrt(8r) * EC - EC)) / EC for r in rs]
    da = [abs(SQ.spectrum(r * EC, EC).alpha / EC + 1) for r in rs]
    @test issorted(df; rev = true) && issorted(da; rev = true)
    # α → −EC with corrections O(√(EC/EJ)): slope of log|α/EC + 1| vs log(EJ/EC) ≈ −1/2
    sl = (log(da[end]) - log(da[1])) / (log(rs[end]) - log(rs[1]))
    @test -0.6 < sl < -0.4
    @test da[end] < 0.05                                   # within 5 % of −EC at EJ/EC = 800
    @test df[end] < 0.05 && df[1] < 0.15                   # f01 ≈ √(8EJEC) − EC
    # charge dispersion → Koch eq. 2.16 (sign and magnitude), ratio → 1 slowly (corrections O(√(EC/EJ))); beyond
    # EJ/EC ≈ 120 the exact ε_m drops below the double-precision resolution of E_m and cannot be compared
    for m in 0:2
        rat = [SQ.charge_dispersion(r * EC, EC, m) / SQ.koch_dispersion(r * EC, EC, m) for r in (12.5, 25, 50, 100)]
        @test all(>(0), rat)                               # same sign: (−1)^m
        @test issorted(abs.(rat .- 1); rev = true)
        @test abs(rat[end] - 1) < (0.05, 0.15, 0.3)[m+1]   # measured 0.032, 0.120 at EJ/EC = 100
    end
    @test SQ.charge_dispersion(50.0, 1.0, 0) > 0 && SQ.charge_dispersion(50.0, 1.0, 1) < 0
    # levels against Koch eq. 2.11
    for m in 0:2
        @test abs(SQ.levels(400.0, 1.0; nlev = 3)[m+1] - SQ.koch_level(400.0, 1.0, m)) < 0.1
    end
    # matrix element n01 → (EJ/8EC)^¼/√2
    @test abs(SQ.n_matrix(400.0, 1.0; nlev = 2)[1, 2] |> abs) / ((400 / 8)^0.25 / sqrt(2)) - 1 |> abs < 0.01
end

@testset "sqc: ng periodicity and symmetry, Cooper-pair-box limit" begin
    EJ, EC = 3.0, 1.0
    for ng in (0.0, 0.13, 0.37, 0.5, 0.81)
        E = SQ.levels(EJ, EC; ng, nlev = 4)
        @test maximum(abs.(SQ.levels(EJ, EC; ng = ng + 1, nlev = 4) .- E)) < 1e-11
        @test maximum(abs.(SQ.levels(EJ, EC; ng = -ng, nlev = 4) .- E)) < 1e-11
        @test maximum(abs.(SQ.levels(EJ, EC; ng = 1 - ng, nlev = 4) .- E)) < 1e-11
    end
    # EJ → 0: E = 4EC(n − ng)², ground state is the nearest charge state, ⟨n⟩ follows ng (sign of ng!)
    @test SQ.levels(0.0, 1.0; ng = 0.3, nlev = 2) ≈ [4 * 0.3^2, 4 * 0.7^2] atol = 1e-12
    @test SQ.n_matrix(0.1, 1.0; ng = 0.7, nlev = 2)[1, 1] > 0.95
    @test SQ.n_matrix(0.1, 1.0; ng = -0.7, nlev = 2)[1, 1] < -0.95
    @test abs(SQ.n_matrix(0.1, 1.0; ng = 0.2, nlev = 2)[1, 1]) < 0.05
    # gap at the charge degeneracy ng = 1/2 is EJ to first order
    E = SQ.levels(0.05, 1.0; ng = 0.5, nlev = 2)
    @test abs((E[2] - E[1]) / 0.05 - 1) < 1e-3
end

@testset "sqc: phase-grid solver agrees with the charge basis; ground state sits at φ = 0" begin
    for (EJ, EC, ng) in ((13.44, 0.2585, 0.0), (13.44, 0.2585, 0.3), (2.0, 1.0, 0.25))
        E = SQ.levels(EJ, EC; ng, nlev = 4)
        a = SQ.phase_solve(EJ, EC, ng; M = 128, nlev = 4); b = SQ.phase_solve(EJ, EC, ng; M = 256, nlev = 4)
        rich = (16 .* b.E .- a.E) ./ 15                      # O(h⁴) Richardson
        @test maximum(abs.(b.E .- E)) < 1e-4 * (EJ + EC)
        @test maximum(abs.(rich .- E)) < 1e-8 * (EJ + EC)
        @test maximum(abs.(rich .- E)) < maximum(abs.(b.E .- E)) / 20
        # fourth order: halving h cuts the error by ≈ 16
        @test 12 < maximum(abs.(a.E .- E)) / maximum(abs.(b.E .- E)) < 20
    end
    # the potential −EJ cos φ binds the ground state at φ = 0; Hellmann–Feynman ⟨cos φ⟩ = −∂E0/∂EJ
    EJ, EC = 13.44, 0.2585
    r = SQ.phase_solve(EJ, EC, 0.0; M = 256, nlev = 1)
    @test abs(r.φ[argmax(abs2.(r.ψ[:, 1]))]) < 0.02
    c = SQ.phase_cos_expect(r, 0)
    d = 1e-5
    hf = -(SQ.levels(EJ + d, EC; nlev = 1)[1] - SQ.levels(EJ - d, EC; nlev = 1)[1]) / (2d)
    @test abs(c - hf) < 1e-4
    @test c > 0.9
end

@testset "sqc: Ambegaokar–Baratoff, EJ, LJ, junction numbers" begin
    Δ = SQ.bcs_gap(1.2)
    @test Δ / SQ.qe * 1e6 ≈ 1.764 * SQ.kB * 1.2 / SQ.qe * 1e6
    @test isapprox(Δ / SQ.qe * 1e6, 182.4117; atol = 1e-3)              # µeV, Al Tc = 1.2 K
    @test isapprox(SQ.ab_icrn(Δ) * 1e6, 286.5316; atol = 1e-3)          # πΔ/2e in µV
    @test SQ.ab_icrn(Δ) ≈ π / 2 * Δ / SQ.qe
    @test SQ.ab_icrn(Δ; T = 0.05) ≈ SQ.ab_icrn(Δ) rtol = 1e-12             # T ≪ Tc
    @test SQ.ab_icrn(SQ.gap_T(Δ, 1.2, 1.19); T = 1.19) < 0.15SQ.ab_icrn(Δ)
    @test SQ.gap_T(Δ, 1.2, 1.3) == 0
    # EJ/h = Ic/(4πe): 1 nA ↔ 0.49673 GHz;  LJ = Φ0/(2π Ic): 1 µA ↔ 329.106 pH
    @test isapprox(SQ.J_to_GHz(SQ.ej_from_ic(1e-9)), 0.4967; atol = 1e-4)
    @test isapprox(SQ.lj_from_ic(1e-6) * 1e12, 329.106; atol = 1e-2)
    @test SQ.ic_from_ej(SQ.ej_from_ic(3.3e-8)) ≈ 3.3e-8
    j = SQ.junction(; Tc = 1.2, EJ_GHz = 13.44, Jc = 2e5)
    @test j.Ic * j.Rn ≈ SQ.ab_icrn(Δ) rtol = 1e-12
    @test j.area_um2 ≈ j.Ic / 2e5 * 1e12
    @test SQ.junction(; Rn = j.Rn).Ic ≈ j.Ic rtol = 1e-12
    # SQUID: EJ(0) = EJΣ, EJ(Φ0/2) = |d| EJΣ, symmetric SQUID vanishes at Φ0/2
    @test SQ.squid_ej(10.0, 0.2, 0.0) ≈ 10.0
    @test SQ.squid_ej(10.0, 0.2, 0.5) ≈ 2.0
    @test SQ.squid_ej(10.0, 0.0, 0.5) < 1e-12
    @test SQ.squid_ej(10.0, 0.3, 0.37) ≈ 10.0 * abs(cos(π * 0.37)) * sqrt(1 + 0.09 * tan(π * 0.37)^2)
    @test SQ.squid_asym(4.0, 6.0) ≈ 0.2
end

@testset "sqc: CPW conformal mapping, λ/4 resonator" begin
    @test SQ.ellipk(0.0) ≈ π / 2
    @test SQ.ellipk(1 / sqrt(2)) ≈ 1.8540746773013719 rtol = 1e-14     # Γ(1/4)²/(4√π)
    @test SQ.ellipk(sin(π / 6)) ≈ 1.6857503548125961 rtol = 1e-14       # A&S Table 17.1, α = 30°
    for k in (0.05, 0.2, 0.45, 0.7, 0.9, 0.99)
        kp = sqrt(1 - k^2)
        @test SQ.kratio(k) * SQ.kratio(kp) ≈ 1 rtol = 1e-13
        # Hilberg (1969) closed forms, accurate to 8 ppm
        hk = k <= 1 / sqrt(2) ? log(2(1 + sqrt(kp)) / (1 - sqrt(kp))) / π : π / log(2(1 + sqrt(k)) / (1 - sqrt(k)))
        @test SQ.kratio(k) ≈ hk rtol = 1e-5
    end
    # k0 = 1/√2 (w = (√2 + 1)·2s ... i.e. K = K'): Z0 = η0/(4√εeff); in vacuum η0/4
    s = 1e-6; w = 2s / (sqrt(2) - 1)
    @test SQ.cpw(w, s, 1.0).Z0 ≈ SQ.η0 / 4 rtol = 1e-12
    c = SQ.cpw(10e-6, 6e-6, 11.45)
    @test c.eeff ≈ (11.45 + 1) / 2
    @test c.Cl ≈ 4SQ.ε0 * c.eeff / SQ.kratio(c.k0) rtol = 1e-12
    @test 50 < c.Z0 < 52                                                # the usual 50 Ω geometry on Si
    # finite substrate: ε_eff falls from (εr+1)/2 (h → ∞) towards 1 (h → 0)
    es = [SQ.cpw(10e-6, 6e-6, 11.45; h).eeff for h in (1e-3, 100e-6, 20e-6, 5e-6, 1e-6)]
    @test issorted(es; rev = true)
    @test es[1] ≈ c.eeff rtol = 1e-3
    @test 1 < es[end] < 0.6c.eeff
    # resonator: lumped LC has the same frequency
    rq = SQ.quarter_wave(4.29e-3, 10e-6, 6e-6, 11.45)
    @test 1 / (2π * sqrt(rq.Lr * rq.Cr)) ≈ rq.f0 rtol = 1e-12
    @test SQ.quarter_wave_length(rq.f0, 10e-6, 6e-6, 11.45) ≈ 4.29e-3 rtol = 1e-12
    @test isapprox(rq.f0 / 1e9, 7.002; atol = 2e-3)
    # coplanar strips: C′ → ∞ as the gap closes, and C′ = ε0 εeff K′/K
    @test SQ.cps_cl(100e-6, 1e-6, 11.45) > SQ.cps_cl(100e-6, 30e-6, 11.45)
end

@testset "sqc: dispersive shift (Koch 3.8) vs exact multilevel JC; Purcell" begin
    x = SQ.design_from_f01(5.0, 52)
    @test SQ.spectrum(x.EJ, x.EC).f01 ≈ 5.0 rtol = 1e-12
    E = SQ.levels(x.EJ, x.EC; nlev = 6); n = SQ.n_matrix(x.EJ, x.EC; nlev = 6)
    d = Float64[]
    for g in (0.12, 0.06, 0.03)
        k = SQ.koch_chi(E, n, 7.0, g); e = SQ.jc_chi_exact(E, n, 7.0, g)
        push!(d, abs(k.chi - e.chi) / abs(e.chi))
        @test sign(k.chi) == sign(e.chi) == -1                   # qubit below the resonator: χ < 0
        @test e.fr1 - e.fr0 ≈ 2e.chi
    end
    @test d[2] < 0.01 && d[3] < d[2] / 3                           # corrections O((g/Δ)²)
    # the two-level formula misses the |2⟩ level; Koch eq. 3.12 approximates 3.8
    k = SQ.koch_chi(E, n, 7.0, 0.06)
    # eq. 3.12 (g12 = √2 g, α = −EC) is crude here: χ01 and χ12/2 nearly cancel, so the 6 % smaller g12²/g01² of the
    # real transmon (1.88 instead of 2) moves χ by ~35 %; same sign and order of magnitude only
    @test 0.5 < SQ.chi_approx(0.06, 5.0 - 7.0, x.EC) / k.chi < 1
    @test abs(0.06^2 / (5.0 - 7.0)) > 3abs(k.chi)
    @test SQ.purcell_t1(60e6, -2e9, 0.65e6) ≈ (2e9 / 60e6)^2 / (2π * 0.65e6)
end

@testset "sqc: two-qubit exchange, ZZ vs exact diagonalisation, gate times, coherence error" begin
    for (J, Δ, a1, a2) in ((0.001, 0.2, -0.3, -0.3), (0.002, -0.15, -0.25, -0.32), (0.001, 0.5, -0.2, -0.2))
        ζ = SQ.zz_static(J, Δ, a1, a2); ζx = SQ.zz_exact(5.0 + Δ, a1, 5.0, a2, J)
        @test abs(ζ / ζx - 1) < 1e-3
    end
    # harmonic vs matrix-element capacitive coupling agree for a transmon
    x = SQ.design_from_f01(5.0, 52); n01 = abs(SQ.n_matrix(x.EJ, x.EC; nlev = 2)[1, 2])
    C = SQ.c_from_ec(x.EC)
    @test SQ.cap_J_n(0.3e-15, C, C, n01, n01) / 1e9 ≈ SQ.cap_J(0.3e-15, C, C, 5.0, 5.0) rtol = 0.02
    @test SQ.bus_J(0.06, 0.06, -2.0, -1.8) ≈ 0.06 * 0.06 / 2 * (1 / -2.0 + 1 / -1.8)
    @test SQ.gate_time_2q("cz", 10e6) * 1e9 ≈ 35.35533905932738
    @test SQ.gate_time_2q("iswap", 10e6) * 1e9 ≈ 25.0
    @test_throws ArgumentError SQ.gate_time_2q("swap", 10e6)
    # coherence-limited error: T2 = 2T1 → only amplitude damping, 1 − F = t/(3T1) for one qubit
    @test SQ.coherence_error(30e-9, 1, 100e-6, 200e-6) ≈ 30e-9 / (3 * 100e-6) rtol = 1e-9
    @test SQ.coherence_error(30e-9, 2, 100e-6, 200e-6) ≈ 4 / 5 * 2 * 15e-9 / 100e-6 rtol = 1e-9
    @test SQ.tphi(100e-6, 100e-6) ≈ 200e-6
    @test SQ.tphi(100e-6, 200e-6) == Inf
end

@testset "sqc: floating double-pad transmon from a Maxwell matrix" begin
    # grounded limit: pad 2 tied to ground (huge C2g) → β = Cg/CΣ and CΣ = C1g + C12 + Cg + CJ
    C1g, C12, Cg, CJ = 30e-15, 40e-15, 3e-15, 5e-15
    big = 1e-9
    Cm = [C1g+C12+Cg -C12 -Cg; -C12 big+C12 0.0; -Cg 0.0 Cg+10e-15]
    ft = SQ.floating_transmon(Cm; CJ)
    @test ft.CΣ ≈ C1g + C12 + Cg + CJ rtol = 1e-4
    @test ft.beta ≈ Cg / (C1g + C12 + Cg + CJ) rtol = 1e-4
    # symmetric coupler (C13 = C23) does not couple to the odd (qubit) mode
    S = [80 -30 -5; -30 80 -5; -5 -5 40] .* 1e-15
    @test abs(SQ.floating_transmon(S).beta) < 1e-12
    @test SQ.floating_transmon(S).CΣ ≈ 30e-15 + 50e-15 / 2
    # the coplanar estimate is monotone in the pad width
    u = 1e-6
    cs = [SQ.floating_transmon(SQ.pad_capacitance(; Lp = 100u, Wp, s = 30u, gp = 30u, wc = 30u, lc = 100u, sc = 30u).Cm).CΣ for Wp in (200u, 300u, 400u)]
    @test issorted(cs)
    @test_throws ArgumentError SQ.floating_transmon([1.0 2.0; 3.0 1.0])
end

@testset "sqc: bad arguments throw" begin
    @test_throws ArgumentError SQ.charge_hamiltonian(-1.0, 1.0, 0.0, 10)
    @test_throws ArgumentError SQ.charge_hamiltonian(1.0, 0.0, 0.0, 10)
    @test_throws ArgumentError SQ.charge_hamiltonian(1.0, 1.0, NaN, 10)
    @test_throws ArgumentError SQ.ec_from_c(-1e-15)
    @test_throws ArgumentError SQ.bcs_gap(0.0)
    @test_throws ArgumentError SQ.junction(; Tc = 1.2, T = 1.5, EJ_GHz = 10.0)
    @test_throws ArgumentError SQ.junction(; Ic = 1e-8, Rn = 1e4)
    @test_throws ArgumentError SQ.junction(; Ic = -1e-8)
    @test_throws ArgumentError SQ.cpw(-1e-6, 6e-6, 11.45)
    @test_throws ArgumentError SQ.cpw(10e-6, 6e-6, 0.5)
    @test_throws ArgumentError SQ.ellipk(1.0)
    @test_throws ArgumentError SQ.squid_ej(1.0, 1.5, 0.0)
    @test_throws ArgumentError SQ.tphi(100e-6, 300e-6)
    @test_throws ArgumentError SQ.design_from_f01(-5.0, 50)
end
