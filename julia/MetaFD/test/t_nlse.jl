# Core regression tests of the split-step NLSE / GNLSE / coupled-SHG solver (add-on src/nlse.jl).
# References: scripts/20_nlse.jl and results/nlse/summary.txt (sections a–f), Agrawal "Nonlinear Fiber Optics"
# (Gaussian dispersive broadening eq. 3.2.7, soliton sech, SPM φ = γP0L), Boyd (SHG undepleted / tanh² / sinc²).
using LinearAlgebra, FFTW
addon("nlse.jl")

# Er-fibre soliton parameters, identical to scripts/20_nlse.jl
const NL_β2 = -21.7e-3                  # ps²/m
const NL_γ = 1.3e-3                     # 1/(W m)
const NL_T0 = 0.100 / 1.7627            # ps (FWHM 100 fs sech²)
const NL_P0 = abs(NL_β2) / (NL_γ * NL_T0^2)
const NL_LD = NL_T0^2 / abs(NL_β2)
nl_soliton(Ns, g; scheme = :rk4ip, dz = NL_LD / 200, kw...) =
    SplitStep(Ns * sqrt(NL_P0) .* sech.(g.t ./ NL_T0), dispersion_beta(g.Ω, [NL_β2]), KerrModel(g, NL_γ; kw...), dz;
              dt = g.dt, scheme = scheme)
nl_run(p, L) = (propagate!(p, L); field(p))
"∫ (β2/2)|∂_T A|² + (γ/2)|A|⁴ dT: the NLSE Hamiltonian (conserved for β-series D, γ Kerr, s = fR = 0)."
function nl_hamiltonian(A, g, β2, γ)
    At = ifft(fft(A) .* (-im .* g.Ω))           # A = Σ Ã e^{-iΩT}  ->  ∂_T A = Σ (-iΩ) Ã e^{-iΩT}
    sum(β2 / 2 .* abs2.(At) .+ γ / 2 .* abs2.(A) .^ 2) * g.dt
end
const NL_D33 = 25e-12
nl_nLN(λ) = sellmeier_LN(λ, :e)
"CW (plane-wave) coupled-SHG run on an 8-point grid, as shg_cw in scripts/20_nlse.jl."
function nl_shg_cw(λ, I0; L, dz, kw...)
    g = TimeGrid(8, 1.0)
    D, m, info = shg_setup(nl_nLN, λ, g; d_eff = NL_D33, kw...)
    p = SplitStep(hcat(fill(sqrt(I0), g.N), zeros(g.N)), D, m, dz; dt = g.dt, scheme = :rk4ip)
    zs, sn = propagate!(p, L; nsave = round(Int, L / dz))
    zs, [abs2(s[1, 1]) for s in sn], [abs2(s[1, 2]) for s in sn], info
end

@testset "nlse: N=1 soliton shape + energy (ssfm, rk4ip)" begin
    # summary (a): rk4ip 5.2e-11, ssfm 8.7e-7 over 10 L_D at dz = L_D/200; here 3 L_D on a 2^10 grid
    g = TimeGrid(2^10, 40NL_T0); A0 = sqrt(NL_P0) .* sech.(g.t ./ NL_T0); E0 = sum(abs2, A0) * g.dt
    for (sch, tol) in ((:ssfm, 1e-5), (:rk4ip, 2e-8))
        p = nl_soliton(1, g; scheme = sch); A = nl_run(p, 3NL_LD)
        @test maximum(abs.(abs.(A) .- abs.(A0))) / sqrt(NL_P0) < tol
        @test abs(energies(p)[1] / E0 - 1) < 1e-12
        # the soliton only acquires the phase exp(i γ P0 z / 2)
        i0 = argmax(abs.(A0))
        @test abs(A[i0] / A0[i0] - cis(NL_γ * NL_P0 * 3NL_LD / 2)) < 10tol
    end
end

@testset "nlse: dispersion-only Gaussian = Agrawal eq. 3.2.7 (sign of β2 and chirp)" begin
    g = TimeGrid(2^11, 60NL_T0); T0 = NL_T0
    A0 = exp.(-g.t .^ 2 ./ (2T0^2))
    for β2 in (NL_β2, +0.05), zr in (0.7, 3.0)
        z = zr * T0^2 / abs(β2)
        p = SplitStep(A0, dispersion_beta(g.Ω, [β2]), KerrModel(g, 0.0), z / 7; dt = g.dt, scheme = :ssfm)
        A = nl_run(p, z)
        q = T0^2 - im * β2 * z
        Aan = T0 ./ sqrt(q) .* exp.(-g.t .^ 2 ./ (2q))
        @test maximum(abs.(A .- Aan)) < 1e-12
        # rms width T(z) = T0 sqrt(1 + (z/L_D)²)
        LD = T0^2 / abs(β2); w = sqrt(sum(g.t .^ 2 .* abs2.(A)) / sum(abs2.(A)))
        @test w / (T0 / sqrt(2) * sqrt(1 + (z / LD)^2)) ≈ 1 atol = 1e-10
    end
    # β3 term and loss α: D = iβ3Ω³/6 - α/2 -> exact multiplier
    α = 0.3; β3 = 1e-4; z = 0.5
    p = SplitStep(A0, dispersion_beta(g.Ω, [0.0, β3]; α), KerrModel(g, 0.0), z / 3; dt = g.dt, scheme = :rk4ip)
    @test nl_run(p, z) ≈ ifft(fft(A0) .* exp.((im * β3 .* g.Ω .^ 3 ./ 6 .- α / 2) .* z)) rtol = 1e-12
    @test energies(p)[1] / (sum(abs2, A0) * g.dt) ≈ exp(-α * z) rtol = 1e-12
end

@testset "nlse: linearity (γ = 0) and pure SPM φ = γ P0 L" begin
    g = TimeGrid(2^10, 40NL_T0)
    D = dispersion_beta(g.Ω, [NL_β2, 1e-5])
    a = exp.(-g.t .^ 2 ./ (2NL_T0^2)); b = sech.((g.t .- 3NL_T0) ./ NL_T0) .* cis.(2 .* g.t ./ NL_T0)
    P(x) = nl_run(SplitStep(x, D, KerrModel(g, 0.0), NL_LD / 10; dt = g.dt, scheme = :rk4ip), NL_LD)
    @test P(2a .+ (1 - 3im) .* b) ≈ 2P(a) .+ (1 - 3im) .* P(b) rtol = 1e-12
    # summary (c): pure SPM, exact phase (relative error ~1e-15), intensity unchanged
    P0 = 5e3; A0 = sqrt(P0) .* exp.(-g.t .^ 2 ./ (2NL_T0^2)); L = 2.5π / (NL_γ * P0)
    for sch in (:ssfm, :rk4ip)
        A = nl_run(SplitStep(A0, zeros(g.N), KerrModel(g, NL_γ), L / 100; dt = g.dt, scheme = sch), L)
        err = maximum(abs.(A .- A0 .* cis.(NL_γ .* abs2.(A0) .* L))) / sqrt(P0)
        @info "nlse SPM $(sch) err $(err)"
        @test err < (sch === :ssfm ? 1e-12 : 1e-4)   # rk4ip: 3.3e-5 (RK4 on the SPM rotation)
    end
end

@testset "nlse: Hamiltonian + energy conservation, N=2 breather" begin
    g = TimeGrid(2^11, 60NL_T0); z0 = π / 2 * NL_LD
    A0 = 2sqrt(NL_P0) .* sech.(g.t ./ NL_T0)
    H0 = nl_hamiltonian(A0, g, NL_β2, NL_γ); E0 = sum(abs2, A0) * g.dt
    # SSFM with the exact SPM substep is unitary: energy to roundoff, H to O(dz²)
    ps = nl_soliton(2, g; scheme = :ssfm, dz = z0 / 400); _, ss = propagate!(ps, z0; nsave = 8)
    @test maximum(abs(sum(abs2, s) * g.dt / E0 - 1) for s in ss) < 1e-12
    @test maximum(abs(nl_hamiltonian(vec(s), g, NL_β2, NL_γ) / H0 - 1) for s in ss) < 1e-3
    # RK4IP (not norm-preserving): both drift at O(dz⁴)
    p = nl_soliton(2, g; dz = z0 / 1000); zs, sn = propagate!(p, z0; nsave = 8)
    eH = maximum(abs(nl_hamiltonian(vec(s), g, NL_β2, NL_γ) / H0 - 1) for s in sn)
    eE = maximum(abs(sum(abs2, s) * g.dt / E0 - 1) for s in sn)
    @info "nlse N=2 conservation rk4ip dH $(eH) dE $(eE)"
    @test eH < 1e-6
    @test eE < 1e-8
    # H is nontrivial along the way: the kinetic part changes by O(1) during the breathing
    Ak(A) = (At = ifft(fft(A) .* (-im .* g.Ω)); sum(abs2, At) * g.dt)
    @test maximum(Ak(vec(s)) for s in sn) / Ak(A0) > 1.5
    # summary (b): N=2 recurrence at z0 (rk4ip, dz = z0/2000 -> 2.2e-9); here dz = z0/400
    @test maximum(abs.(abs.(field(p)) .- abs.(A0))) / maximum(abs.(A0)) < 1e-6
end

@testset "nlse: GNLSE (self-steepening + Raman) photon number conservation" begin
    # With s = 1/ω0 and the Raman response the energy is NOT conserved, the photon number Σ|Ã|²/(ω0+Ω) is.
    g = TimeGrid(2^11, 60NL_T0); ω0 = omega_of_lambda(1.55); z0 = π / 2 * NL_LD
    nph(A) = sum(abs2.(fft(A)) ./ (ω0 .+ g.Ω))
    p = nl_soliton(2, g; dz = z0 / 400, s = 1 / ω0, raman = true)
    A0 = field(p); n0 = nph(A0); E0 = energies(p)[1]
    propagate!(p, z0); A = field(p)
    @test abs(nph(A) / n0 - 1) < 1e-6
    @test energies(p)[1] / E0 - 1 < -1e-4          # Raman red-shift loses energy
    # Raman self-frequency shift: spectral centroid moves to the red (Ω < 0, lower optical frequency)
    S = abs2.(fft(A)); @test sum(g.Ω .* S) / sum(S) < -0.1
    # Raman response is normalised (h̃(0) = 1) and causal (zero for t < 0 half of the grid)
    hw = raman_blow_wood(g); @test hw[1] ≈ 1 atol = 1e-14
    h = real(ifft(hw)); @test maximum(abs.(h[g.N÷2+2:end])) < 1e-10 * maximum(abs.(h))
end

@testset "nlse: split-step convergence order (ssfm 2, rk4ip 4)" begin
    # summary (d): local rates ssfm 1.93..2.00, rk4ip 3.58..3.95 (N=2 soliton to z0)
    g = TimeGrid(2^10, 40NL_T0); z0 = π / 2 * NL_LD
    ns = tier_on(:full) ? [128, 256, 512, 1024] : [128, 256, 512]
    for (kw, lab) in (((;), "Kerr"), ((s = 1 / omega_of_lambda(1.55), raman = true), "GNLSE"))
        ref = nl_run(nl_soliton(2, g; dz = z0 / 4096, kw...), z0)
        for (sch, ord) in ((:ssfm, 2), (:rk4ip, 4))
            e = [norm(nl_run(nl_soliton(2, g; scheme = sch, dz = z0 / n, kw...), z0) .- ref) / norm(ref) for n in ns]
            q = conv_order(z0 ./ ns, e)
            @info "nlse $(lab) $(sch) order $(round(q; digits = 3)) errs $(e)"
            @test abs(q - ord) < (ord == 4 ? 0.25 : 0.1)
        end
    end
end

@testset "nlse: LiNbO3 dispersion (Zelmon) golden" begin
    # summary (e): n_e 2.13756, n_g 2.18232, β2 0.09949 ps²/m at 1550; β2(1064) 0.23865; ZDW 1.9134 µm
    b = beta_coeffs(nl_nLN, 1.55; order = 3)
    @test nl_nLN(1.55) ≈ 2.13756 atol = 1e-5
    @test b[2] * C_M_PS ≈ 2.18232 atol = 1e-5
    @test b[3] ≈ 0.09949 atol = 1e-5
    @test beta_coeffs(nl_nLN, 1.064; order = 2)[3] ≈ 0.23865 atol = 1e-5
    z = zdw(nl_nLN, 1.5, 2.5); @test z ≈ 1.9134 atol = 1e-4
    @test abs(beta_coeffs(nl_nLN, z; order = 2)[3]) < 1e-6
    @test isnan(zdw(nl_nLN, 1.0, 1.5))                    # no sign change -> NaN
    # β2 from kderivs equals finite differences of n: β2 = (2 n' + ω n'')/c in ω
    @test group_index(nl_nLN, 1.55) ≈ b[2] * C_M_PS rtol = 1e-14
    # the full-dispersion D(Ω) expands into the β series near Ω = 0
    Ω = [-0.3, -0.1, 0.05, 0.2]
    Dk = dispersion_index(Ω, 1.55, nl_nLN); Db = dispersion_beta(Ω, b[3:4])
    @test maximum(abs.(Dk .- Db) ./ abs.(Db)) < 2e-2
    # bins outside the Sellmeier band are absorbed
    Dout = dispersion_index([-1000.0, 0.0], 1.55, nl_nLN; absorb = 2.0)
    @test Dout[1] == complex(-2.0) && Dout[2] == 0
    golden("nlse", "beta2_1550_ps2_per_m" => b[3], "ng_1550" => b[2] * C_M_PS, "beta3_1550" => b[4], "zdw_um" => z;
           rtol = 1e-7)
end

@testset "nlse: CW SHG in LiNbO3 (undepleted, tanh², Manley–Rowe, sinc², QPM (2/π)²)" begin
    λ = 1.064
    Δk, Lc = shg_mismatch(nl_nLN, λ); n1 = nl_nLN(λ); n2 = nl_nLN(λ / 2)
    @test Lc ≈ λ * 1e-6 / (4abs(n2 - n1)) rtol = 1e-12
    Γ = shg_gamma(λ, n1, n2, NL_D33)
    # Γ² = 8π² d² / (n1² n2 ε0 c λ²)  (Boyd, intensity form)
    @test Γ^2 ≈ 8π^2 * NL_D33^2 / (n1^2 * n2 * EPS0_SI * C_SI * (λ * 1e-6)^2) rtol = 1e-12
    # summary (f) golden: Lc 3.4089 µm, Γ 1.2579e-3 W^-1/2
    @test Lc * 1e6 ≈ 3.4089 atol = 1e-4
    @test Γ ≈ 1.2579e-3 rtol = 1e-4
    I0 = 1e13; LNL = 1 / (Γ * sqrt(I0))
    zs, I1, I2, _ = nl_shg_cw(λ, I0; L = 0.01LNL, dz = 0.01LNL / 50, phase_matched = true)
    @test abs(I2[end] / (Γ^2 * I0^2 * zs[end]^2) - 1) < 2e-4
    zs, I1, I2, _ = nl_shg_cw(λ, I0; L = 2LNL, dz = LNL / 100, phase_matched = true)
    @test maximum(abs.(I2 .- I0 .* tanh.(Γ * sqrt(I0) .* zs) .^ 2)) / I0 < 1e-8
    @test maximum(abs.(I1 .+ I2 .- I0)) / I0 < 1e-10
    # mismatched, undepleted: sinc² law, first maximum at Lc
    zs, I1, I2, _ = nl_shg_cw(λ, 1e8; L = 3Lc, dz = Lc / 200)
    an = Γ^2 * 1e8^2 .* (sin.(Δk .* zs ./ 2) ./ (Δk / 2)) .^ 2
    @test maximum(abs.(I2 .- an)) / maximum(an) < 1e-5
    @test zs[argmax(I2[1:round(Int, 1.5 * 200)])] / Lc ≈ 1 atol = 6e-3
    # QPM with resolved domains Λ = 2Lc: (2/π)² of perfect PM; averaged QPM equals domains
    Lq = 40Lc
    _, _, I2q, _ = nl_shg_cw(λ, 1e8; L = Lq, dz = Lc / 50, qpm = :domains, Λ = 2Lc)
    _, _, I2p, _ = nl_shg_cw(λ, 1e8; L = Lq, dz = Lc / 50, phase_matched = true)
    _, _, I2a, _ = nl_shg_cw(λ, 1e8; L = Lq, dz = Lc / 10, qpm = :averaged, Λ = 2Lc)
    @test I2q[end] / I2p[end] / (2 / π)^2 ≈ 1 atol = 3e-3
    @test I2a[end] / I2q[end] ≈ 1 atol = 1e-2
    # wrong-period QPM (Λ = 3Lc) does not grow
    _, _, I2w, _ = nl_shg_cw(λ, 1e8; L = Lq, dz = Lc / 50, qpm = :domains, Λ = 3Lc)
    @test maximum(I2w) < 0.02 * I2q[end]
    golden("nlse", "Lc_1064_um" => Lc * 1e6, "Gamma_1064" => Γ, "qpm_over_pm_1064" => I2q[end] / I2p[end]; rtol = 1e-7)
end

@testset "nlse: pulsed SHG energy conservation (GVM, averaged QPM)" begin
    # summary (f) pulsed: |E1+E2-E0|/E0 ~ 1e-11..1e-13
    λ = 1.55; g = TimeGrid(2^9, 4.0); T0 = 0.1 / 1.7627; I0 = 1e13
    _, Lc = shg_mismatch(nl_nLN, λ)
    D, m, info = shg_setup(nl_nLN, λ, g; d_eff = NL_D33, qpm = :averaged, Λ = 2Lc)
    @test info.gvm ≈ 0.3019e3 rtol = 1e-3                 # 0.3019 ps/mm (summary)
    p = SplitStep(hcat(sqrt(I0) .* sech.(g.t ./ T0), zeros(g.N)), D, m, 2e-6; dt = g.dt, scheme = :rk4ip)
    E0 = sum(energies(p)); propagate!(p, 2e-4)
    e = energies(p)
    @test abs(sum(e) / E0 - 1) < 1e-9
    @test 1e-3 < e[2] / E0 < 0.5
end

@testset "nlse: determinism, Float32 path, errors" begin
    g = TimeGrid(2^9, 40NL_T0)
    r1 = nl_run(nl_soliton(2, g; dz = NL_LD / 50, s = 1e-3, raman = false), NL_LD)
    r2 = nl_run(nl_soliton(2, g; dz = NL_LD / 50, s = 1e-3, raman = false), NL_LD)
    @test r1 == r2
    # Float32 storage follows the Float64 run to single precision
    p32 = SplitStep(2sqrt(NL_P0) .* sech.(g.t ./ NL_T0), dispersion_beta(g.Ω, [NL_β2]), KerrModel(g, NL_γ; ctype = ComplexF32),
                    NL_LD / 50; dt = g.dt, scheme = :rk4ip, ctype = ComplexF32)
    @test eltype(p32.A) == ComplexF32
    r64 = nl_run(nl_soliton(2, g; dz = NL_LD / 50), NL_LD)
    @test norm(nl_run(p32, NL_LD) .- r64) / norm(r64) < 1e-4
    # resolved QPM domains: a state off the dz lattice is an error
    D, m, _ = shg_setup(nl_nLN, 1.064, TimeGrid(8, 1.0); d_eff = NL_D33, qpm = :domains, Λ = 6.8e-6)
    p = SplitStep(hcat(ones(8), zeros(8)), D, m, 1e-7; dt = 0.125); p.z = 1.234e-8
    @test_throws ErrorException propagate!(p, 1e-5)
    # under-resolved Raman grid warns
    @test_logs (:warn, r"under-resolved") match_mode = :any raman_blow_wood(TimeGrid(64, 64 * 0.01))
end

tier_on(:gpu) && @eval Main using CUDA        # separate top-level statement (world age)
if tier_on(:gpu)
    @testset "nlse: GPU (CUFFT) = CPU" begin
        g = TimeGrid(2^12, 60NL_T0); z0 = π / 2 * NL_LD
        A0 = 3sqrt(NL_P0) .* sech.(g.t ./ NL_T0)
        for kw in ((;), (s = 1 / omega_of_lambda(1.55), raman = true))
            pc = nl_soliton(3, g; dz = z0 / 1000, kw...); propagate!(pc, z0)
            pg = SplitStep(A0, dispersion_beta(g.Ω, [NL_β2]), KerrModel(g, NL_γ; dev = CuArray, kw...), z0 / 1000;
                           dt = g.dt, scheme = :rk4ip, dev = CuArray)
            propagate!(pg, z0)
            @test maximum(abs.(field(pg) .- field(pc))) / maximum(abs.(A0)) < 1e-10      # summary (h): 2.6e-11
        end
    end
end
