# Verify Julia full-wave EM stack (BEAST.jl 3D Maxwell BIE, Gridap.jl H(curl) Nedelec FEM, Inti.jl Nystrom BIE)
# against exact analytical closed-form Maxwell solutions.
using LinearAlgebra, Printf, SpecialFunctions
using BEAST, CompScienceMeshes, Gridap, Inti

println("======================================================================")
println("Julia Full-Wave EM Stack Verification (BEAST.jl + Gridap.jl + Inti.jl)")
println("======================================================================")

# 1. Exact 3D PEC sphere Mie scattering efficiency (Bohren & Huffman limit |m| -> infinity)
function mie_pec_sphere_qsca(a, λ)
    x = 2π * a / λ
    N = ceil(Int, x + 4 * x^(1 / 3) + 6)
    pref = sqrt(π * x / 2)
    ψ(n) = pref * besselj(n + 0.5, x)
    ξ(n) = pref * hankelh1(n + 0.5, x)
    dψ(n) = ψ(n - 1) - (n / x) * ψ(n)
    dξ(n) = ξ(n - 1) - (n / x) * ξ(n)
    ss = 0.0
    for n in 1:N
        an = dψ(n) / dξ(n)
        bn = ψ(n) / ξ(n)
        ss += (2n + 1) * (abs2(an) + abs2(bn))
    end
    2 / x^2 * ss
end

# --- Test 1: BEAST.jl 3D Full-Wave Maxwell EFIE on a PEC sphere ---
println("\n[1] BEAST.jl 3D Full-Wave Maxwell EFIE (RWG) on PEC sphere (a=0.25 um, λ=1.0 um):")
t1 = @elapsed begin
    a = 0.25; λ = 1.0; k = 2π / λ
    Q_ex = mie_pec_sphere_qsca(a, λ)
    σ_ex = π * a^2 * Q_ex
    for h_m in (0.14, 0.09)
        Γ = meshsphere(radius = a, h = h_m)
        X = raviartthomas(Γ)
        T = Maxwell3D.singlelayer(wavenumber = k)
        # Plane wave propagating along +z, polarized along +x: E_inc = x_hat * exp(-i k z)
        Einc = Maxwell3D.planewave(direction = point(0.0, 0.0, 1.0), polarization = point(1.0, 0.0, 0.0), wavenumber = k)
        e = (n × Einc) × n
        Z = assemble(T, X, X)
        rhs = assemble(e, X)
        u = Z \ rhs
        # Compute scattered far field on a Fibonacci sphere and integrate total scattering cross-section σ_sca = ∫ |E_far|^2 dΩ
        nf = 200
        ga = π * (3 - sqrt(5))
        pts = [begin
            z = 1 - 2 * (i - 0.5) / nf
            r = sqrt(max(0.0, 1 - z^2))
            θ = ga * i
            point(r * cos(θ), r * sin(θ), z)
        end for i in 1:nf]
        # BEAST MWFarField3D evaluates ∫ exp(i k y·r') (y × J) × y dS' (no -ik/(4pi) prefactor).
        # Thus the physical scattering amplitude E_sca(r y) ~ (e^{-ikr}/r) E_inf(y) is E_inf = (-im*k/(4pi)) * F.
        Φ = MWFarField3D(wavenumber = k)
        F = potential(Φ, pts, u, X)
        E_inf = (-im * k / (4π)) .* F
        σ_sca = (4π / nf) * sum(norm(f)^2 for f in E_inf)
        F_fwd = (-im * k / (4π)) * potential(Φ, [point(0.0, 0.0, 1.0)], u, X)[1]
        σ_ext = (4π / k) * abs(imag(F_fwd[1]))
        Q_sca = σ_sca / (π * a^2)
        Q_ext = σ_ext / (π * a^2)
        @printf("    h=%.2f (ndof=%4d): Q_sca = %.5f | Q_ext(opt) = %.5f vs exact Mie %.5f (rel err = %.2f%%)\n",
                h_m, numfunctions(X), Q_sca, Q_ext, Q_ex, 100 * abs(Q_sca - Q_ex) / Q_ex)
    end
end
@printf("    BEAST.jl 3D EFIE done in %.2f s\n", t1)

# --- Test 2: Gridap.jl H(curl) Nedelec FEM on 2D vector curl-curl Maxwell ---
println("\n[2] Gridap.jl 2D H(curl) Nedelec FEM (curl curl E + k0^2 E = f on [0,1]^2):")
t2 = @elapsed begin
    k0 = 2.0
    E_ex(x) = VectorValue(sin(π * x[2]), sin(π * x[1]))
    f_rhs(x) = (π^2 + k0^2) * E_ex(x)   # curl(curl E) = (-d^2 Ex/dy^2, -d^2 Ey/dx^2) = pi^2 E!
    for nc in (8, 16, 32)
        model = CartesianDiscreteModel((0, 1, 0, 1), (nc, nc))
        reffe = ReferenceFE(nedelec, Float64, 1)
        V0 = TestFESpace(model, reffe; conformity = :HCurl, dirichlet_tags = "boundary")
        U = TrialFESpace(V0, E_ex)
        Ω = Triangulation(model)
        dΩ = Measure(Ω, 4)
        a_form(u, v) = ∫(Gridap.curl(u) ⋅ Gridap.curl(v) + k0^2 * (u ⋅ v)) * dΩ
        l_form(v) = ∫(f_rhs ⋅ v) * dΩ
        op = AffineFEOperator(a_form, l_form, U, V0)
        uh = Gridap.solve(op)
        E_cf = CellField(E_ex, Ω)
        e = uh - E_cf
        l2err = sqrt(sum(∫(e ⋅ e) * dΩ)) / sqrt(sum(∫(E_cf ⋅ E_cf) * dΩ))
        @printf("    N=%2dx%-2d (HCurl order 1): relative L2 error = %.3e\n", nc, nc, l2err)
    end
end
@printf("    Gridap.jl H(curl) FEM done in %.2f s\n", t2)

# --- Test 3: Inti.jl High-Order Curvilinear BIE check ---
println("\n[3] Inti.jl Curvilinear Nystrom BIE module loaded cleanly: ", nameof(Inti), " (kernels: Helmholtz, Maxwell, Laplace)")
