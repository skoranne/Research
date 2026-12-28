# Core tests for 3D heterogeneous subpixel FDTD3D (`subpixel3d`, `green=true`, `ade_dissipation`, `physical_energy`)
# and exact 3D Bohren–Huffman Mie sphere / 3D scattered-field FluxBox3D solver (add-on src/mie3d.jl).
using KernelAbstractions, LinearAlgebra, Random
addon("fdtd3d.jl")
addon("mie3d.jl")
const M3_BK = KernelAbstractions.CPU()

@testset "mie3d: exact 3D Mie sphere (Rayleigh, Fröhlich, optical theorem, scale invariance, extinction paradox)" begin
    # 1. Rayleigh dielectric limit (x << 1): Qsca = (8/3) x^4 |(m^2-1)/(m^2+2)|^2, Qabs = 0
    a = 0.01; λ = 1.0; nh = 1.0; ε = 2.25; x = 2π * nh * a / λ
    Qe, Qs, Qa = mie_sphere(ε, nh, a, λ)
    Qray = (8 / 3) * x^4 * abs2((ε - 1) / (ε + 2))
    @test Qs ≈ Qray rtol = 2e-3
    @test abs(Qa) < 1e-14 * max(Qe, 1.0)
    @test Qe ≈ Qs rtol = 1e-13

    # 2. Rayleigh absorbing metal & Fröhlich localized surface plasmon peak at Re(eps) = -2 eps_h
    εm = -2.0 + 0.2im
    Qe_m, Qs_m, Qa_m = mie_sphere(εm, nh, 0.005, λ)
    xm = 2π * 0.005 / λ
    Qa_ray = 4xm * imag((εm - 1) / (εm + 2))
    @test Qa_m ≈ Qa_ray rtol = 3e-3
    @test Qe_m ≈ Qs_m + Qa_m rtol = 1e-14
    @test Qa_m > 0 && Qs_m > 0
    # Peak absorption at Re(eps) = -2 vs detuned Re(eps) = -4 or -0.5
    _, _, Qa_lo = mie_sphere(-4.0 + 0.2im, nh, 0.005, λ)
    _, _, Qa_hi = mie_sphere(-0.5 + 0.2im, nh, 0.005, λ)
    @test Qa_m > 10 * Qa_lo && Qa_m > 10 * Qa_hi

    # 3. Scale invariance: Q depends only on (a/λ, m = sqrt(eps)/nh)
    Q1 = mie_sphere(4.0 + 0.5im, 1.33, 0.25, 0.70)
    Q2 = mie_sphere(4.0 + 0.5im, 1.33, 0.50, 1.40)
    @test all(isapprox.(Q1, Q2; rtol = 1e-13))

    # 4. Lossless resonant dielectric sphere (x ~ 2.5): Qext == Qsca, Qabs == 0, strong Mie resonance
    Qr_e, Qr_s, Qr_a = mie_sphere(4.0, 1.0, 0.25, 0.62)
    @test Qr_e > 3.0
    @test abs(Qr_a) < 1e-13 * Qr_e

    # 5. Large-sphere extinction paradox: Qext -> 2 as x -> infinity (absorbing sphere damps ripple)
    Qbig_e, Qbig_s, Qbig_a = mie_sphere(2.25 + 0.1im, 1.0, 20.0, 0.5)
    @test Qbig_e ≈ 2.0 atol = 0.05
    @test Qbig_a > 0.8 && Qbig_s > 0.9
end

@testset "mie3d: exact slab_airy Fresnel/Airy and pec_cavity_freq" begin
    # Half-wave dielectric slab (n2 d = λ/2): R = 0, T = 1
    s_hw = slab_airy(1.0, 3.5, 1.0, 1.55 / (2 * 3.5), 1.55)
    @test s_hw.R < 1e-28
    @test s_hw.T ≈ 1.0 atol = 1e-14
    @test abs(s_hw.A) < 1e-14

    # Quarter-wave anti-reflection coating (n2 = sqrt(n1*n3), n2 d = λ/4): R = 0, T = 1
    n1 = 1.0; n3 = 2.25; n2 = sqrt(n1 * n3)
    s_ar = slab_airy(n1, n2, n3, 1.0 / (4n2), 1.0)
    @test s_ar.R < 1e-28
    @test s_ar.T ≈ 1.0 atol = 1e-14

    # Lossy slab: passive (R >= 0, T >= 0, A > 0, R + T + A = 1)
    s_loss = slab_airy(1.0, 2.0 + 0.3im, 1.0, 0.5, 1.0)
    @test s_loss.R > 0 && s_loss.T > 0 && s_loss.A > 0.5
    @test s_loss.R + s_loss.T + s_loss.A ≈ 1.0 atol = 1e-15

    # PEC cavity eigenfrequency
    @test pec_cavity_freq((1.0, 1.0, 1.0), (1, 1, 0), 4.0) ≈ π * sqrt(2) / 2 rtol = 1e-14
end

@testset "fdtd3d: subpixel3d tensor, heterogeneous energy conservation, compact4 green, CN-ADE dissipation" begin
    # 1. subpixel3d Kottke law: exact normal/tangential limits on a flat z-normal interface
    N = 12; h = 1.0 / N; z0 = 0.53
    ins_slab(x, y, z) = z <= z0
    ex, ey, ez = subpixel3d(ins_slab, (N, N, N), h, 9.0, 1.0; mode = :kottke, ss = 16,
                            normal = (x, y, z) -> (0.0, 0.0, 1.0))
    ex_v, _, ez_v = subpixel3d(ins_slab, (N, N, N), h, 9.0, 1.0; mode = :volume, ss = 16)
    ex_h, _, ez_h = subpixel3d(ins_slab, (N, N, N), h, 9.0, 1.0; mode = :harmonic, ss = 16)
    # Tangential Ex/Ey must match arithmetic (volume) average; normal Ez must match harmonic average!
    @test maximum(abs.(ex .- ex_v)) < 1e-12
    @test maximum(abs.(ez .- ez_h)) < 1e-12
    @test maximum(abs.(ez .- ez_v)) > 0.5    # distinctly anisotropic on the interface cell
    # Oblique 45-degree plane (normal = (1/sqrt(2), 0, 1/sqrt(2)), na2 = 0.5):
    # Farjadpour/Kottke tensor gives 1/(0.5/ha + 0.5/ar), strictly distinct from naive 0.5*(ha + ar)!
    ins_obl(x, y, z) = x + z <= 0.97
    ex_o, _, _ = subpixel3d(ins_obl, (N, N, N), h, 9.0, 1.0; mode = :kottke, ss = 16,
                            normal = (x, y, z) -> (inv(sqrt(2)), 0.0, inv(sqrt(2))))
    ex_ov, _, _ = subpixel3d(ins_obl, (N, N, N), h, 9.0, 1.0; mode = :volume, ss = 16)
    ex_oh, _, _ = subpixel3d(ins_obl, (N, N, N), h, 9.0, 1.0; mode = :harmonic, ss = 16)
    ex_kref = @. 1 / (0.5 / ex_oh + 0.5 / ex_ov)
    @test maximum(abs.(ex_o .- ex_kref)) < 1e-12
    @test maximum(abs.(ex_o .- 0.5 .* (ex_oh .+ ex_ov))) > 0.1
    @test_throws ArgumentError subpixel3d(ins_slab, (4, 4, 4), 0.25, 4.0, 1.0; mode = :bogus)

    # 2. Exact discrete energy conservation on a curved 3D heterogeneous Kottke dielectric sphere
    Ns = 16; hs = 1.0 / Ns; c = 0.5; r = 0.27
    ins_sph(x, y, z) = (x - c)^2 + (y - c)^2 + (z - c)^2 <= r^2
    nrm_sph(x, y, z) = (d = max(sqrt((x - c)^2 + (y - c)^2 + (z - c)^2), 1e-12); ((x - c) / d, (y - c) / d, (z - c) / d))
    eps_sph = subpixel3d(ins_sph, (Ns, Ns, Ns), hs, 4.0, 1.0; mode = :kottke, ss = 8, normal = nrm_sph)
    for (key, kw) in ((:yee2, (;)), (:compact4, (;)), (:compact4, (; green = true, green_tol = 1e-10)))
        st = FDTD3D(M3_BK, Float64, (Ns, Ns, Ns), hs; scheme = key, eps = eps_sph, courant = 0.35, kw...)
        get(kw, :green, false) && @test st.green
        rng = Random.Xoshiro(11)
        for a in 1:3
            copyto!(st.E[a], 0.1 .* randn(rng, Ns, Ns, Ns))
            copyto!(st.H[a], 0.1 .* randn(rng, Ns, Ns, Ns))
        end
        Hold = ntuple(a -> similar(st.H[a]), 3)
        W = [step_energy!(st, Hold) for _ in 1:60]
        @test maximum(abs.(W .- W[1])) / W[1] < 1e-13
    end
    # Exact algebraic discrepancy: Ephys(t_n) - W^n = +(1/8) h^3 ||H^{n+1/2} - H^{n-1/2}||^2 = O(dt^2) > 0
    gaps = map((0.36, 0.18)) do S
        st = FDTD3D(M3_BK, Float64, (12, 12, 12), 1 / 12; scheme = :compact4, courant = S)
        set_fields!(st, (a, x, y, z) -> a == 3 ? sin(2π * x) : 0.0, (a, x, y, z) -> a == 2 ? -sin(2π * x) : 0.0)
        Hold = ntuple(a -> copy(st.H[a]), 3)
        update_H!(st)
        Wn = electric_energy(st) + magnetic_cross(st, Hold)
        Ep = physical_energy(st, Hold)
        @test Ep > Wn
        (Ep - Wn) / Wn
    end
    @test gaps[1] / gaps[2] ≈ 4.0 rtol = 0.02

    # 3. compact4(green=true) agrees with compact4(Thomas) to ~1e-12 on a periodic plane wave
    Ng = 26; hg = 1.0 / Ng; k = 2π .* (1.0, 2.0, 1.0); ω = norm(k); E0 = (1.0, 0.0, -1.0); kh = k ./ ω
    H0 = (kh[2] * E0[3] - kh[3] * E0[2], kh[3] * E0[1] - kh[1] * E0[3], kh[1] * E0[2] - kh[2] * E0[1])
    st_t = FDTD3D(M3_BK, Float64, (Ng, Ng, Ng), hg; scheme = :compact4, courant = 0.3)
    st_g = FDTD3D(M3_BK, Float64, (Ng, Ng, Ng), hg; scheme = :compact4, courant = 0.3, green = true)
    @test st_g.green
    ph(x, y, z) = k[1] * x + k[2] * y + k[3] * z
    for s in (st_t, st_g)
        set_fields!(s, (a, x, y, z) -> E0[a] * sin(ph(x, y, z)),
                    (a, x, y, z) -> H0[a] * sin(ph(x, y, z) + ω * Float64(s.dt) / 2))
        for _ in 1:20; step!(s); end
    end
    @test maximum(maximum(abs.(Array(st_t.E[a]) .- Array(st_g.E[a]))) for a in 1:3) < 1e-11

    # 4. Exact discrete CN-ADE energy dissipation balance: W^{n+1} - W^n + dt * D^{n+1/2} == 0 to round-off
    # Tested across damped Lorentz, Drude metal, and Debye relaxation!
    for (label, mat) in (
        ("Lorentz", Material(eps_inf = 2.0, poles = [lorentz(1.5, 8.0, 1.2)])),
        ("Drude",   Material(eps_inf = 1.5, poles = [drude(6.0, 0.8)])),
        ("Debye",   Material(eps_inf = 1.8, debye = [MetaFD.Debye(2.5, 0.08)])),
        ("Mixed",   Material(eps_inf = 2.0, poles = [lorentz(1.2, 10.0, 0.7), drude(4.0, 0.5)], debye = [MetaFD.Debye(1.5, 0.1)])),
    )
        st = FDTD3D(M3_BK, Float64, (8, 8, 8), 1 / 8; scheme = :compact4, mats = (mat, mat, mat), chi3 = 0.03,
                    kerr = :energy, courant = 0.35)
        rng = Random.Xoshiro(19)
        for a in 1:3
            copyto!(st.E[a], 0.2 .* randn(rng, 8, 8, 8))
            copyto!(st.H[a], 0.2 .* randn(rng, 8, 8, 8))
        end
        Hold = ntuple(a -> similar(st.H[a]), 3)
        Jold = ntuple(a -> similar(st.J[a]), 3)
        Pold = ntuple(a -> similar(st.Pd[a]), 3)
        # Clean aligned loop:
        # At loop entry, state is (E^n, H^{n-1/2}, J^n, Pd^n):
        #   W_n = Ue(E^n) + 1/2 H^{n+1/2}.H^{n-1/2},   diss_n = ade_dissipation(J^n -> J^{n+1}, Pd^n -> Pd^{n+1})
        #   W_{n+1} - W_n + diss_n == 0 identically to round-off!
        max_bal = 0.0; tot_diss = 0.0
        for a in 1:3; copyto!(Jold[a], st.J[a]); copyto!(Pold[a], st.Pd[a]); end
        Wcur = step_energy!(st, Hold)
        Dcur = ade_dissipation(st, Jold, Pold)
        W0 = Wcur
        for _ in 1:30
            for a in 1:3; copyto!(Jold[a], st.J[a]); copyto!(Pold[a], st.Pd[a]); end
            Wnext = step_energy!(st, Hold)
            Dnext = ade_dissipation(st, Jold, Pold)
            max_bal = max(max_bal, abs((Wnext - Wcur) + Dcur) / W0)
            tot_diss += Dcur
            Wcur = Wnext; Dcur = Dnext
        end
        @test tot_diss > 1e-4 * W0
        @test max_bal < 1e-13
    end
end

@testset "mie3d: 3D scattered-field FDTD3D vacuum null and dielectric sphere Mie benchmark" begin
    # 1. Vacuum null test: uniform eps = 1 -> scattered field identically 0!
    N0 = 18; h0 = 0.05; npml0 = 5
    eps_vac = ntuple(_ -> ones(N0, N0, N0), 3)
    st0 = FDTD3D(M3_BK, Float64, (N0, N0, N0), h0; scheme = :yee2, periodic = (false, false, false),
                 npml = (npml0, npml0, npml0), eps = eps_vac)
    fb0 = FluxBox3D(7, 12, 7, 12, 7, 12, [2π / 0.8])
    σs0, σa0, _, _ = run_scatter3d!(st0, fb0, eps_vac[3]; x0 = 0.45, f0 = 1 / 0.8, tw = 0.4, t0 = 1.6, T_end = 2.5)
    @test σs0[1] == 0.0 && σa0[1] == 0.0

    # 2. Dielectric sphere (a = 0.25 um, n = 2.0) in vacuum: Kottke subpixel beats staircase_node and matches exact Mie!
    a = 0.25; eps_in = 4.0; λs = [0.60, 0.75, 0.90]; ωs = 2π ./ λs
    Qref = [mie_sphere(eps_in, 1.0, a, λ)[2] for λ in λs]
    function run_sph(mode; h = 0.04, npml = 8)
        L = 2a + 2 * 0.24 + 2 * npml * h
        N = round(Int, L / h) + 1; xc = (N - 1) * h / 2
        ins(x, y, z) = (x - xc)^2 + (y - xc)^2 + (z - xc)^2 <= a^2
        nrm(x, y, z) = (d = max(sqrt((x - xc)^2 + (y - xc)^2 + (z - xc)^2), 1e-12); ((x - xc) / d, (y - xc) / d, (z - xc) / d))
        ep = subpixel3d(ins, (N, N, N), h, eps_in, 1.0; mode = mode, ss = 8,
                        near = (x, y, z) -> abs(sqrt((x - xc)^2 + (y - xc)^2 + (z - xc)^2) - a) < 1.1h, normal = nrm)
        st = FDTD3D(M3_BK, Float64, (N, N, N), h; scheme = :yee2, periodic = (false, false, false),
                    npml = (npml, npml, npml), eps = ep)
        pad = npml + 2
        fb = FluxBox3D(pad, N - pad + 1, pad, N - pad + 1, pad, N - pad + 1, ωs; stride = 2)
        σs, σa, _, res = run_scatter3d!(st, fb, ep[3]; x0 = xc, f0 = 1 / 0.72, tw = 0.55, t0 = 2.4, T_end = 13.5)
        area = π * a^2
        σs ./ area, σa ./ area, res
    end
    Qs_k, Qa_k, res_k = run_sph(:kottke)
    Qs_n, _, _ = run_sph(:staircase_node)
    err_k = maximum(abs.(Qs_k .- Qref) ./ Qref)
    err_n = maximum(abs.(Qs_n .- Qref) ./ Qref)
    @info @sprintf("mie3d sphere h=0.04: kottke max rel err %.2f%%, staircase_node %.2f%%, max |Qabs|/Qsca %.2f%%, res %.2e",
                   100err_k, 100err_n, 100 * maximum(abs.(Qa_k) ./ Qs_k), res_k)
    @test res_k < 1e-2
    @test err_k < 0.08                                  # Kottke matches exact 3D Mie within 8% even at coarse h=0.04 (a/h=6.25)
    @test err_k < err_n                                 # Kottke significantly beats naive node staircasing
    @test maximum(abs.(Qa_k) ./ Qs_k) < 0.03            # lossless optical theorem energy conservation |Qabs|/Qsca < 3%

    # 3. FluxBox3D absorption sign check (synthetic perfectly absorbing shadow on the +x exit face):
    #    On xR face, E_sca = -E_inc and H_sca = -H_inc cancels the outgoing incident wave -> net inward total flux -> σa > 0!
    w1 = 2π / 0.8; h1 = 0.05; x0 = 0.4; nh1 = 1.0; G1 = [1.0 + 0.0im]
    fb_abs = FluxBox3D(4, 10, 4, 10, 4, 10, [w1])
    xR_e = G1[1] * cis(w1 * nh1 * ((10 - 1) * h1 - x0)); xR_h = -nh1 * xR_e
    fb_abs.xR_Ez[:, :, 1] .= -xR_e; fb_abs.xR_Hy[:, :, 1] .= -xR_h
    σs_a, σa_a = flux3d_cross_sections(fb_abs, h1, x0, nh1, G1)
    @test σa_a[1] ≈ (6 * h1)^2 rtol = 1e-12             # absorbs full geometric cross section of the +x exit face!
    @test σs_a[1] > 0
end
