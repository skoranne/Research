# 1D nonlinear dispersive Maxwell (src/nlmaxwell1d.jl): leapfrog + Crank–Nicolson ADEs + Newton constitutive solve.
# References: results/nonlinear1d/summary.txt (sections B, C; scripts/07_nonlinear_1d.jl), README "Energy",
# "Nonlinear optics"; analytic Fresnel, undepleted-pump SHG, Kerr SPM; fully discrete dispersion relation.
include(joinpath(@__DIR__, "lib_nl1d.jl"))

@testset "nl1d: fully discrete dispersion relation (leapfrog + CN ADE) on Fourier modes" begin
    # every eigenvalue λ = e^{-iω dt} of the one-step map of a Fourier mode must satisfy
    #   ε(ω̃) (2 sin(ω dt/2)/dt)^2 = k'^2,  ω̃ = (2/dt) tan(ω dt/2)  (CN = bilinear transform)
    # exactly (round-off): this pins the ADE coefficients q, 2-q, dt b0, dt a0/2 ∓ a1 and the leapfrog.
    mats = [Material(eps_inf = 2.25), Material(eps_inf = 2.25, poles = [lorentz(3.0, 1.0)]),
            Material(eps_inf = 2.25, poles = [lorentz(3.0, 1.0, 0.1)]), Material(eps_inf = 1.5, debye = [Debye(2.0, 0.7)]),
            Material(eps_inf = 1.0, poles = [drude(2.0, 0.3), critical_point(0.8, -0.5, 2.5, 0.3)]),
            Material(eps_inf = 3.0, poles = [lorentz(1.0, 2.0, 0.05)], debye = [Debye(0.7, 1.3)])]
    for (q, mat) in enumerate(mats), (scheme, m) in ((:compact4, 5), (:yee2, 9), (:compact6, 13))
        M, dt, kp = nl1d_mode_matrix(mat, 64, 0.05, m; scheme = scheme)
        λ = eigvals(M)
        lossy = any(p -> p.b1 > 0, mat.poles) || !isempty(mat.debye)
        for l in λ
            # Drude (b0 = 0): a static polarisation P = const, J = 0 is an exact steady state (λ = 1, ω = 0)
            any(p -> p.b0 == 0, mat.poles) && abs(l - 1) < 1e-9 && continue
            res, ω = nl1d_disp_residual(mat, l, dt, kp)
            @test res < 1e-10
            # stability / passivity: |λ| = 1 lossless, |λ| < 1 with loss
            lossy ? (@test abs(l) < 1 - 1e-7) : (@test abs(abs(l) - 1) < 1e-12)
        end
    end
    # the vacuum branch converges to ω = k / n at O((k h)^4) + O((ω dt)^2)
    M, dt, kp = nl1d_mode_matrix(Material(eps_inf = 2.25), 64, 0.05, 5; courant = 0.1)
    ω = maximum(abs.(angle.(eigvals(M)))) / dt
    @test ω ≈ (2π * 5 / 3.2) / 1.5 rtol = 2e-4
end

@testset "nl1d: convergence order (smooth pulse, periodic, dt ∝ h^2)" begin
    Ns = tier_on(:full) ? [64, 128, 256, 512] : [64, 128, 256]
    hs = 4 ./ Ns
    e4 = [nl1d_pulse_error(N; scheme = :compact4) for N in Ns]
    e2 = [nl1d_pulse_error(N; scheme = :yee2) for N in Ns]
    @test conv_order(hs, e4) ≥ 3.9
    @test conv_order(hs, e2) ≈ 2 atol = 0.1
    @test e4[end] < e2[end] / 100
    # plain leapfrog at fixed Courant is 2nd order in time (README: "2 with plain leapfrog")
    ef = [nl1d_pulse_error(N; scheme = :compact4, dt_h2 = false) for N in [64, 128, 256]]
    @test conv_order(4 ./ [64, 128, 256], ef) < 2.5
    golden("nl1d", "pulse_err_compact4_N128" => e4[2], "pulse_err_yee2_N128" => e2[2]; rtol = 1e-8)
    if tier_on(:full)
        e6 = [nl1d_pulse_error(N; scheme = :compact6) for N in Ns]
        @test conv_order(hs, e6) ≥ 3.9
    end
end

@testset "nl1d: discrete energy (summary C): conservation, Kerr laws, χ2 defect, damping" begin
    # results/nonlinear1d/summary.txt C: energy law 3.19e-15, pointwise 3.48e-05, +chi2 4.95e-03 (maxima reached
    # within the first 2000 steps), damped W monotone, W_end/W_0 = 0.1060 after 2e4 steps.
    ns = tier_on(:full) ? 20000 : 2000
    We, ste = nl1d_energy_trace(:energy; nsteps = ns)
    Wp, _ = nl1d_energy_trace(:pointwise; nsteps = ns)
    W2, _ = nl1d_energy_trace(:energy; chi2 = 0.15, nsteps = ns)
    @test nl1d_reldrift(We) < 2e-14
    @test nl1d_reldrift(Wp) ≈ 3.48e-5 rtol = 2e-3
    @test nl1d_reldrift(W2) ≈ 4.95e-3 rtol = 2e-3
    @test ste.newton_fail == 0
    Wd, _ = nl1d_energy_trace(:energy; damping = 0.05, nsteps = 20000)
    @test all(diff(Wd) .<= 1e-13 * Wd[1])                    # passivity: monotone non-increasing
    @test Wd[end] / Wd[1] ≈ 0.1060 atol = 6e-5
    golden("nl1d", "energy_drift_pointwise" => nl1d_reldrift(Wp), "energy_drift_chi2" => nl1d_reldrift(W2),
           "energy_damped_ratio" => Wd[end] / Wd[1]; rtol = 1e-6)
    # the energy law also conserves W with yee2 (any skew-adjoint pair of operators)
    Wy, _ = nl1d_energy_trace(:energy; nsteps = 500, scheme = :yee2)
    @test nl1d_reldrift(Wy) < 2e-14
end

@testset "nl1d: Fresnel r, t at a vacuum | n = 2 interface (CW), O(h^2) convergence" begin
    hs = [0.04, 0.02, 0.01]
    rt = [nl1d_fresnel(h) for h in hs]
    r = first.(rt); t = [x[2] for x in rt]
    @test all(abs(x[3] - 0.05) < 2e-5 for x in rt)          # soft source launches E0 = amp h /(2n) each way
    @test abs(r[2] - 1 / 3) < 3e-3
    @test abs(t[2] - 2 / 3) < 1e-3
    @test abs(r[3] - 1 / 3) < 7e-4
    @test abs(t[3] - 2 / 3) < 2e-4
    @test conv_order(hs, abs.(r .- 1 / 3)) ≥ 1.8
    @test conv_order(hs, abs.(t .- 2 / 3)) ≥ 1.6
    golden("nl1d", "fresnel_r_h0.02" => r[2], "fresnel_t_h0.02" => t[2]; rtol = 1e-6)
end

@testset "nl1d: Kerr self-phase Δφ = k0 (3χ3|A|^2/8n) L and third-harmonic scaling" begin
    # index-matched (eps 2.25 everywhere) so the χ3 slab has no linear reflection
    h = 0.02; n = 1.5; L = 8.0; N = round(Int, 16 / h); z = (0:N-1) .* h; χ3 = 0.5
    mats = [Material(eps_inf = 2.25), Material(eps_inf = 2.25, chi3 = χ3)]
    mat = [4 <= z[i] < 4 + L ? 2 : 1 for i in 1:N]
    ip = round(Int, 13 / h)
    res = Dict()
    for E0 in (0.05, 0.1)
        A, st = nl1d_cw(mats, mat, h; E0 = E0, nsrc = n, ms = (1, 3))
        Al, _ = nl1d_cw(mats, ones(Int, N), h; E0 = E0, nsrc = n, ms = (1, 3))
        a = abs(Al[1][ip])
        # the linear run's 3ω DFT bin is window leakage (≈1e-3 of the fundamental): subtract it
        res[E0] = (dφ = angle(A[1][ip] / Al[1][ip]), th = 2π * 3χ3 * a^2 / (8n) * L, A3 = abs(A[2][ip] - Al[2][ip]), a = a,
                   lin3 = abs(Al[2][ip]), fail = st.newton_fail)
    end
    for E0 in (0.05, 0.1)
        r = res[E0]
        @test r.dφ > 0                                          # n2 > 0: phase delay (e^{-iωt} convention)
        @test r.dφ / r.th ≈ 1 atol = 0.01
        @test r.lin3 < 2e-3 * r.a                               # no harmonics without χ3 (leakage only)
        @test r.fail == 0
    end
    @test res[0.1].dφ / res[0.05].dφ ≈ 4 rtol = 0.01            # Δφ ∝ I
    # TH ∝ E^3 in the small-signal limit; the phase-matched TH is detuned by SPM/XPM at the higher power (7.6)
    @test 7.2 < res[0.1].A3 / res[0.05].A3 < 8.2
    @test res[0.05].A3 > 10 * res[0.05].lin3                   # the χ3 TH is real, not leakage
    golden("nl1d", "kerr_dphi_E0.1" => res[0.1].dφ, "kerr_TH_ratio" => res[0.1].A3 / res[0.05].A3; rtol = 1e-6)
end

@testset "nl1d: χ2 SHG small signal: phase-matched growth K = ω2 χ2 |A1|^2/(4n), E^2 scaling, sign" begin
    # nondispersive (phase-matched) index-matched χ2 slab [4, 12]: dA2/dz = K (undepleted pump)
    h = 0.0125; n = 1.5; L = 8.0; N = round(Int, 16 / h); z = (0:N-1) .* h
    shg_run(χ2, E0) = nl1d_cw([Material(eps_inf = 2.25), Material(eps_inf = 2.25, chi2 = χ2)],
                          [4 <= z[i] < 4 + L ? 2 : 1 for i in 1:N], h; E0 = E0, nsrc = n, ms = (1, 2), courant = 0.3)[1]
    A = shg_run(0.02, 0.05)
    a = abs(A[1][round(Int, 3 / h)])
    K = 2 * 2π * 0.02 * a^2 / (4n)
    i6 = round(Int, 6 / h) + 1; i12 = round(Int, 12 / h) + 1; i14 = round(Int, 14 / h) + 1
    slope = (abs(A[2][i12]) - abs(A[2][i6])) / (z[i12] - z[i6])
    @test slope / K ≈ 1 atol = 5e-3
    # absolute phase: dA2/dz = +i K A1^2 for χ2 > 0 (E = Re[A e^{-iωt}]), so A2 / A1^2 = i K z
    @test angle(A[2][i12] / A[1][i12]^2) ≈ π / 2 atol = 0.05
    @test abs(A[2][i14]) ≈ abs(A[2][i12]) rtol = 1e-3          # no growth after the slab
    @test abs(A[2][round(Int, 3 / h)]) < 2e-2 * abs(A[2][i14]) # only the weak (mismatched) backward SH before it
    A2x = shg_run(0.02, 0.1)
    @test abs(A2x[2][i14]) / abs(A[2][i14]) ≈ 4 rtol = 1e-2   # SH ∝ E1^2 (4.014: cascaded χ2^2 correction)
    An = shg_run(-0.02, 0.05)
    @test abs(An[2][i14] + A[2][i14]) < 3e-2 * abs(A[2][i14])  # χ2 -> -χ2 flips the SH sign (basis of QPM)
    @test abs(An[1][i14] - A[1][i14]) < 1e-4 * abs(A[1][i14])  # fundamental: only O(χ2^2) cascade changes
    golden("nl1d", "shg_slope_over_K" => slope / K; rtol = 1e-6)
end

@testset "nl1d: χ2 energy flow (Manley–Rowe): pump depletion balances SH power" begin
    # strong conversion in the phase-matched χ2 slab: power flux n Σ_m |A_m|^2 conserved through the slab
    h = 0.0125; n = 1.5; L = 8.0; N = round(Int, 16 / h); z = (0:N-1) .* h
    # (nondispersive => every harmonic is phase matched and the cascade feeds 3ω, 4ω, ...: sum 8 harmonics)
    A, st = nl1d_cw([Material(eps_inf = 2.25), Material(eps_inf = 2.25, chi2 = 0.15)],
                    [4 <= z[i] < 4 + L ? 2 : 1 for i in 1:N], h; E0 = 0.1, nsrc = n, ms = 1:8, courant = 0.3)
    P(i) = sum(abs2(A[m][i]) for m in 1:8)
    iin = round(Int, 3 / h); iout = round(Int, 14 / h)
    conv = abs2(A[2][iout]) / abs2(A[1][iin])
    @test conv > 0.04                                         # really depleted (5.3 %)
    @test abs2(A[1][iout]) < abs2(A[1][iin]) * (1 - conv)     # pump lost what SH (+ cascade) gained
    @test P(iout) / P(iin) ≈ 1 atol = 1e-3                    # 0.99996
    @test st.newton_fail == 0
end

@testset "nl1d: LiNbO3 1064->532 Maker fringe vs undepleted analytic (summary B, 8 um sub-case)" begin
    # results/nonlinear1d/summary.txt B (24 um): max|A2| / (2K/Δk) = 1.055, fringe period 6.592 vs 2Lc 6.818;
    # QPM growth 1.008 x (2/π)K. The fast tier runs an 8 um slab (one fringe maximum at z = Lc).
    Lslab = tier_on(:full) ? 24.0 : 8.0
    r = nl1d_ln_shg(; Lslab = Lslab)
    inLN = (r.z .> r.z0 + 0.3) .& (r.z .< r.z0 + Lslab - 0.3)
    A1m = mean(abs.(r.F1[inLN]))
    Kth = r.ω2 * r.chi2 * A1m^2 / (4r.n2)
    ratio = maximum(abs.(r.F2[inLN])) / (2Kth / r.Δk)
    @test 0.93 < ratio < 1.1
    # forward pump inside the slab = Airy (Fabry–Perot) amplitude t E0 / |1 - r^2 e^{2i n k0 L}|. NOTE: the summary's
    # "pump within 0.04% of the Fresnel target" holds for L = 24 um only because that L is near |1 - r^2 e^{2iφ}| = 1;
    # at L = 8 um the slab is anti-resonant and the forward pump is t E0/(1 + r^2) = 0.881 t E0.
    rr = (r.n1 - 1) / (r.n1 + 1); tE0 = field_from_intensity(1e9, 1.0) / 1e9 * 2 / (1 + r.n1)
    @test tE0 / (1 + rr^2) * (1 - 1e-3) < A1m < tE0 / (1 - rr^2)  # Airy range of the forward pump
    tier_on(:full) ? (@test A1m ≈ tE0 rtol = 1e-3) : (@test A1m ≈ tE0 / (1 + rr^2) rtol = 3e-3)
    zl = r.z[inLN]; zmax = zl[argmax(abs.(r.F2[inLN]))] - r.z0
    @test abs(zmax - r.Lc) < 0.35                               # first fringe maximum at the coherence length
    if tier_on(:full)
        @test ratio ≈ 1.055 atol = 2e-3
        q = nl1d_ln_shg(; qpm = true, Lslab = 24.0)
        fq = abs.(q.F2[inLN]); A1q = mean(abs.(q.F1[inLN]))
        slope = (fq[end-50] - fq[50]) / (zl[end-50] - zl[50])
        @test slope / (2 / π * q.ω2 * q.chi2 * A1q^2 / (4q.n2)) ≈ 1.008 atol = 2e-3
    else
        golden("nl1d", "ln_maker_ratio_8um" => ratio; rtol = 1e-6)
    end
end

@testset "nl1d: CPML absorption, symmetry, linearity" begin
    N = 800; h = 0.02; z = (0:N-1) .* h
    f(z) = exp(-((z - 8) / 1.0)^2) * cos(2π * z)
    res = Float64[]
    for npml in (40, 80), dir in (1, -1)
        st = NLMaxwell1D(N, h, [Material()], ones(Int, N); npml = npml)
        set_state!(st, f.(z), -dir .* f.(z .+ h / 2 .+ dir * st.dt / 2))
        for _ in 1:round(Int, 14 / st.dt); MetaFD.step!(st); end
        push!(res, maximum(abs.(st.E[npml+1:N-npml])))
    end
    @test all(res[1:2] .< 5e-7)                              # 40-cell CPML: residual 1.1e-7 of a unit pulse
    @test all(res[3:4] .< 5e-8)                              # 80 cells: 7e-9
    # open boundary without CPML acts as a PEC wall at x = N h (E_{N+1} = 0): image solution f(z-t) - f(2L-z-t);
    # the explicit closure rows make it O(h^2) (pins the boundary closure of dfwd!/dbwd!)
    pec = map((0.04, 0.02, 0.01)) do hp
        Np = round(Int, 8 / hp); zp = (0:Np-1) .* hp; Lw = Np * hp
        g(x) = exp(-((x - 5) / 0.4)^2)
        st = NLMaxwell1D(Np, hp, [Material()], ones(Int, Np); npml = 0, courant = 0.5)
        set_state!(st, g.(zp), -g.(zp .+ hp / 2 .+ st.dt / 2))
        nst = round(Int, 6 / st.dt)
        for _ in 1:nst; MetaFD.step!(st); end
        maximum(abs.(st.E .- (g.(zp .- nst * st.dt) .- g.(2Lw .- zp .- nst * st.dt))))
    end
    @test pec[2] < 2e-3
    @test conv_order([0.04, 0.02, 0.01], collect(pec)) ≈ 2 atol = 0.15
    golden("nl1d", "pec_wall_err_h0.02" => pec[2]; rtol = 1e-6)
    # mirror symmetry on the periodic grid (nonlinear, dispersive): E even about node 1 stays even
    Nn = 128; hh = 0.05; x = (0:Nn-1) .* hh; Lx = Nn * hh
    m = Material(eps_inf = 2.0, poles = [lorentz(1.0, 3.0, 0.02)], chi2 = 0.1, chi3 = 0.05)
    for kerr in (:pointwise, :energy)
        st = NLMaxwell1D(Nn, hh, [m], ones(Int, Nn); periodic = true, kerr = kerr)
        d(xx) = min(xx, Lx - xx)
        set_state!(st, 0.8 .* exp.(-(d.(x) ./ 0.6) .^ 2) .* cos.(4 .* d.(x)), zeros(Nn))
        for _ in 1:400; MetaFD.step!(st); end
        mir = [mod1(2 - i, Nn) for i in 1:Nn]
        @test maximum(abs.(st.E .- st.E[mir])) < 1e-12 * maximum(abs.(st.E))
        # H at half nodes: H_i (x_i + h/2) mirrors to H_{-i} (x_{-i} - h/2 = x_{-i-1} + h/2) with a sign flip
        mirH = [mod1(1 - i, Nn) for i in 1:Nn]
        @test maximum(abs.(st.H .+ st.H[mirH])) < 1e-12 * maximum(abs.(st.H))
    end
    # linearity of the dispersive linear scheme: doubling the source doubles the field exactly
    ml = [Material(), Material(eps_inf = 2.0, poles = [lorentz(1.5, 4.0, 0.1)], debye = [Debye(0.5, 0.3)])]
    mat = [i > 300 ? 2 : 1 for i in 1:N]
    E = map((1.0, 2.0)) do a
        st = NLMaxwell1D(N, h, ml, mat; npml = 40)
        for n in 1:1500; MetaFD.step!(st; src = (200, a * exp(-((st.t - 3) / 0.8)^2) * sin(2π * st.t))); end
        copy(st.E)
    end
    @test maximum(abs.(E[2] .- 2 .* E[1])) < 1e-12 * maximum(abs.(E[2]))
end

@testset "nl1d: CFL limit c dt/h = 1/ρ (stable just below, blows up just above) and Newton guards" begin
    N = 200; h = 0.05
    for scheme in (:compact4, :yee2)
        ρ = stability_rho(STAGGERED[scheme])
        grow = map((0.98, 1.03)) do S
            st = NLMaxwell1D(N, h, [Material()], ones(Int, N); periodic = true, scheme = scheme, courant = S / ρ)
            set_state!(st, [isodd(i) ? 1e-3 : -1e-3 for i in 1:N] .+ 1e-3 .* sin.(2π .* (1:N) ./ N), zeros(N))
            g = 0.0
            for _ in 1:600
                MetaFD.step!(st); g = maximum(abs.(st.E)) / 2e-3
                g > 1e8 && break                               # stop before overflow trips the NaN guard
            end
            g
        end
        @test grow[1] < 10                                     # bounded
        @test grow[2] > 1e6                                    # exponential blow-up detected
    end
    # default dt is 0.9/ρ h
    st = NLMaxwell1D(10, 0.1, [Material()], ones(Int, 10); periodic = true)
    @test st.dt ≈ 0.9 / 1.2 * 0.1
    # Newton guard: a negative Kerr medium driven past the fold of D(E) is counted (and warned once)
    stn = NLMaxwell1D(N, h, [Material(eps_inf = 1.0, chi3 = -1.0)], ones(Int, N); periodic = true)
    set_state!(stn, 0.7 .* sin.(2π .* (1:N) ./ N), zeros(N))
    @test_logs (:warn, r"constitutive solve failed") match_mode = :any begin
        for _ in 1:200; MetaFD.step!(stn); end
    end
    @test stn.newton_fail > 0
    # non-finite E is an error, not a silent NaN
    stb = NLMaxwell1D(N, h, [Material(eps_inf = 1.0, chi3 = 0.1)], ones(Int, N); periodic = true)
    set_state!(stb, fill(NaN, N), zeros(N))
    @test_throws ErrorException MetaFD.step!(stb)
end
