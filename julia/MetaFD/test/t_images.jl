# Method of images between conducting plates (src/images.jl; Brown & Maclay 1969). References: the paper's double sums done by brute force, its asymptotic forms, thermodynamics by
# differentiation, the Lifshitz / Green's-function engine VacuumQED with perfect plates at T = 0 and T > 0, mode sums, 1D FDTD.
for f in ("images", "vacuumqed", "vacuumcell", "spdc", "pgocs", "ocs_cad", "cvqpu"); addon(f * ".jl"); end
using LinearAlgebra
const IMG = Main.Images
const IVQ = Main.VacuumQED
const IVC = Main.VacuumCell

img_double(x; N = 1500) = (s = 0.0; for l in N:-1:1, m in N:-1:1; s += (2x)^4 / (l^2 + (2x)^2 * m^2)^2; end; -s / (4π^2))
@testset "images: stress tensor" begin
    s = IMG.plate_stress(0.7); b = IVC.brown_maclay(0.7); @test s.rho ≈ b.ρ && s.P ≈ b.P && Matrix(s) ≈ Matrix(b.T)
    @test IMG.thermal_functions(0.5)[1] ≈ img_double(0.5) rtol = 1e-5                                # tail of the brute-force sum ~ 1/N^2 ... 1e-6
    for x in (0.3, 0.9); @test IMG.thermal_functions(x)[1] ≈ img_double(x) rtol = 1e-5; end
    for x in (0.07, 0.3, 0.499999, 0.500001, 0.8, 3.0)
        f, g = IMG.thermal_functions(x); h = 1e-5x; @test g ≈ -(IMG.thermal_functions(x + h)[1] - IMG.thermal_functions(x - h)[1]) / 2h rtol = 1e-7
        @test IMG.thermal_functions(1 / 4x)[1] ≈ f / (2x)^4 rtol = 1e-12
    end
    z3 = 1.2020569031595942
    @test IMG.thermal_functions(0.05)[1] ≈ -0.05^3 / 2π * z3 + 0.05^4 * π^2 / 45 rtol = 1e-14         # (30)
    @test IMG.thermal_functions(2.0)[1] ≈ -2 / 8π * z3 + π^2 / 720 - (2 / 4π + 4) * exp(-8π) rtol = 1e-12   # (31)
    for (a, T) in ((1.0, 0.2), (0.6, 1.0), (2.0, 0.9))
        s = IMG.plate_stress(a; T); h = 1e-4
        @test -s.rho + 2s.par + s.P ≈ 0 atol = 1e-13 * abs(s.P) + 1e-14                               # traceless
        @test s.P ≈ -(IMG.free_energy(a + h; T) - IMG.free_energy(a - h; T)) / 2h rtol = 1e-6
        @test s.par ≈ -IMG.free_energy(a; T) / a rtol = 1e-12                                         # (19)
        @test s.rho * a ≈ IMG.free_energy(a; T) - T * (IMG.free_energy(a; T = T + h) - IMG.free_energy(a; T = T - h)) / 2h rtol = 1e-6
        g = IVQ.Planar(IVQ.PEC(), IVQ.PEC(), a); @test IVQ.casimir_pressure(g; T) + π^2 / 45 * T^4 ≈ s.P rtol = 1e-6
        E, B, _ = IVQ.correlators(g, 0.3a; T); q = IMG.field_squares(a, 0.3a; T); bb = π^2 / 15 * T^4
        @test tr(E) + bb ≈ q.E2 rtol = 1e-6; @test tr(B) + bb ≈ q.B2 rtol = 1e-6
    end
    lo = IMG.plate_stress(1.0; T = 0.03); @test lo.rho ≈ -π^2 / 720 + z3 / π * 0.03^3 rtol = 1e-12; @test lo.P ≈ -π^2 / 240 rtol = 1e-12                       # (34, 35), with 1/pi for the printed 1/pi^2: photon gas in two dimensions
    hi = IMG.plate_stress(1.0; T = 3.0); @test hi.rho ≈ π^2 / 15 * 81 rtol = 1e-12; @test hi.P ≈ π^2 / 45 * 81 - z3 / 4π * 3 rtol = 1e-12                       # (38, 39)
    @test IMG.kelvin(300.0) ≈ IVQ.kelvin2k(300.0) rtol = 1e-7
    E, B, _ = IVQ.correlators(IVQ.Planar(IVQ.PEC(), IVQ.PEC(), 1.0), 0.2); q = IMG.field_squares(1.0, 0.2); @test q.E2 ≈ tr(E) rtol = 1e-7
    c = Main.CVQPU.bm_image(1.0, 0.2); @test q.E2 ≈ c.E2 rtol = 1e-9; @test q.B2 ≈ c.B2 rtol = 1e-9
    @test IMG.field_squares(1.0, 0.2; T = 1e-2).E2 ≈ q.E2 rtol = 1e-4
    @test IMG.field_squares(Inf, 0.5).E2 ≈ 3 / (16π^2 * 0.5^4); @test IMG.field_squares(60.0, 0.5; T = 0.4).E2 ≈ IMG.field_squares(Inf, 0.5; T = 0.4).E2 rtol = 1e-4
    @test_throws DomainError IMG.field_squares(1.0, 1.2)
    w(a, z, T) = (x = IMG.plate_stress(a; T); y = IMG.field_squares(a, z; T); x.P + y.E2); w(1.0, 0.3, 0.5); @test (@allocated w(1.0, 0.3, 0.5)) == 0
    @test IMG.plate_stress(1.0f0; T = 0.4f0) isa IMG.Stress{Float32}
end

@testset "images: tangential null energy (Helfer-Lang 2026, statement supplied by the user, proof not seen)" begin
    chk(T4) = (O = zeros(3, 3); r = IVC.StressResult(0.0, O, O, O, Matrix{Float64}(T4), 1.0, 0.0); (IVC.tangential_null_check(r), IVC.trace_bound_check(r)))
    s = IMG.plate_stress(0.8); @test IMG.null_margin(s) == 0 && abs(IMG.trace_margin(s)) < 1e-15           # ideal plates at T = 0: equality
    for T in (0.0, 0.1, 0.5, 2.0), a in (0.5, 1.0)
        s = IMG.plate_stress(a; T); n, t = chk(Matrix(s)); @test n.ok && t.ok
        @test T == 0 || IMG.null_margin(s) > 0; @test IMG.trace_margin(s) ≈ 2IMG.null_margin(s) atol = 1e-12 * abs(s.P)
    end
    for c in (0.1, 3.6, 1e3)                                                                          # dielectric half-space, 1999 result: P = 0, rho > 0
        h = Main.CVQPU.hl_coefficients(c); P = h.rho - h.Ez - h.Bz; @test abs(P) < 1e-9 && h.rho > 0
        n, t = chk([h.rho 0 0 0; 0 h.rho/2 0 0; 0 0 h.rho/2 0; 0 0 0 0.0]); @test n.ok && t.ok
    end
    n, t = chk(Matrix(IMG.Stress(-1.0, 0.5, -2.0))); @test !n.ok && !t.ok                               # the check fires on a tensor that violates it
end

@testset "images: emitters" begin
    for (k, a, z) in ((5.0, 1.0, 0.3), (11.0, 0.9, 0.45)), ax in (:par, :perp)
        x = [IMG.dipole_rate(k, a, z; axis = ax, r = 1 - e) for e in (2e-3, 1e-3)]; @test 2x[2] - x[1] ≈ IMG.dipole_rate(k, a, z; axis = ax) rtol = 5e-3
    end
    @test IMG.dipole_rate(3.0, 1.0, 0.5) == 0                                                            # below the cut-off k a = pi an in-plane dipole cannot decay
    @test IMG.dipole_rate(400.0, 1.0, 0.41) ≈ 1 atol = 0.03; @test IMG.dipole_rate(5.0, 1.0, 0.3; r = 0.0) == 1
    L = 1.7; k = 2π / 0.8; r1, r2 = 0.6, -0.4; s = 1.0 + 0im
    for n in 0:60; w = (r1 * r2)^n * cis(2k * L * n); s += (n > 0 ? 2w : 0) + w * (r1 * cis(2k * 0.5) + r2 * cis(2k * (L - 0.5))); end
    @test IMG.fabry_perot_1d(k, L, 0.5, r1, r2) ≈ real(s) rtol = 1e-10
    # 1D FDTD: power of a current sheet inside an index-2.2 slab in vacuum over that in the uniform medium. Grid 1/40 wavelength: 1 %
    nslab = 2.2; lam = 1.532; N = 9; Ls = N * lam / 2 / nslab; h = Ls / (N * 30)
    function power(slab)
        np = 60; n = round(Int, Ls / h); M = 2np + 160 + n; i0 = np + 80; ins(i) = !slab || i0 <= i <= i0 + n
        st = MetaFD.NLMaxwell1D(M, h, [Material(name = "a", eps_inf = 1.0), Material(name = "b", eps_inf = nslab^2)], [ins(i) ? 2 : 1 for i in 1:M]; npml = np)
        is = i0 + round(Int, n * 4 / N) + 0; w = 2π / lam; W = 0.0; T1 = 150.0; T2 = T1 + 12lam
        while st.t < T2
            t = st.t; J = (t < 40 ? sinpi(t / 80)^2 : 1.0) * sin(w * (t + st.dt / 2)); E0 = st.E[is]; MetaFD.step!(st; src = (is, J)); t > T1 && (W -= J * (E0 + st.E[is]) / 2 * st.dt)
        end
        W, (is - i0) * h, n * h
    end
    (w1, z, Lx), (w0, _, _) = power(true), power(false); r = (nslab - 1) / (nslab + 1)
    @test abs(w1 / w0) ≈ IMG.fabry_perot_1d(2π / lam * nslab, Lx + 0, z, r, r) rtol = 0.03
end
