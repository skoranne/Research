# 1D nonlinear optics with time-dependent laser forcing (SI-calibrated), CPU, Float64.
#  A. legacy "spatial-only" forcing vs a real laser source: harmonic generation and power laws
#  B. LiNbO3 SHG 1064->532 nm: Maker fringes (coherence length) and QPM vs undepleted analytic
#  C. discrete energy: lossless Lorentz + Kerr (energy-conserving vs pointwise law), damped decay
#  D. dynamical-systems prediction: amplitude-dependent phase velocity of a driven nonlinear wave
#     vs the travelling-wave (kink) orbit family of the reduced ODE
#   julia --project=. scripts/07_nonlinear_1d.jl
ENV["GKSwstype"] = "100"
using MetaFD, Printf, Plots, FFTW, Statistics, OrdinaryDiffEq
const OUT = joinpath(@__DIR__, "..", "results", "nonlinear1d"); mkpath(OUT)
lg = open(joinpath(OUT, "summary.txt"), "w")
say(a...) = (s = string(a...); println(s); println(lg, s); flush(lg))
U = Units()
const ST = MetaFD.step!

"Run with a soft source waveform s(t) at node js; returns state + probe time series at node jp."
function drive!(st, s, js, jp, nsteps; dft = nothing)
    ser = zeros(nsteps)
    for n in 1:nsteps
        ts = st.t + st.dt / 2
        ST(st; src = (js, s(ts)))
        ser[n] = st.E[jp]
        dft === nothing || dft(st, n)
    end
    ser
end
spectrum(ser, dt) = (S = abs.(rfft(ser .* (0.5 .- 0.5cos.(2π .* (0:length(ser)-1) ./ length(ser))))); f = rfftfreq(length(ser), 1 / dt); (f, S))
"amplitude of the soft current needed for launched field E0 in index n (each direction E = amp h/(2n))"
src_amp(E0, n, h) = 2n * E0 / h

# =============================================================================== A
say("== A. legacy forcing vs laser forcing (LiNbO3 e-axis, d33 = 25 pm/V, n2 = 1.8e-19 m^2/W) ==")
LN = lithium_niobate(:e; u = U)
vac = Material(name = "vac")
λp = LASERS[:NdYAG].λnm / 1000; f1 = freq_norm(U, LASERS[:NdYAG].λnm)
nLN = real(refindex(LN, λp))
say(@sprintf("  Nd:YAG %.0f nm: f = %.4f (normalised) = %.1f THz, omega = %.4e rad/s, n_e = %.4f; grid h = 10 nm -> %.0f ppw (pump), %.0f ppw (SH in LN)",
             LASERS[:NdYAG].λnm, f1, f1 / MetaFD.time_unit(U) / 1e12, 2π * f1 / MetaFD.time_unit(U), nLN, λp / nLN / 0.01, λp / 2 / 2.234 / 0.01))
say("  legacy Simulation/fdtd.jl: dz = 1 mm grid for a 1.55 um wavelength (6e-4 points per wavelength), source =")
say("    carrier-free Gaussian exp(-((n-30)/10)^2) in *time steps* (dt = 1.67 ps -> spectrum centred at f = 0,")
say("    no optical carrier; 'frequency = 1.5 eV/hbar' is computed but never used), amplitude 1 in arbitrary units,")
say("    and the nonlinearity multiplied the H update. legacy first_order/kozul/nlcv use spatial-only initial pulses.")
h = 0.01; N = 6000; zLN = (1500, 5500)
mat = [zLN[1] <= i <= zLN[2] ? 2 : 1 for i in 1:N]
function runA(I_Wcm2; legacy = false, chi3_boost = 1.0)
    LNb = Material(name = "LN", eps_inf = LN.eps_inf, poles = LN.poles, chi2 = LN.chi2, chi3 = LN.chi3 * chi3_boost)
    st = NLMaxwell1D(N, h, [vac, LNb], mat; scheme = :compact4, npml = 60)
    las = LaserSource(U, LASERS[:NdYAG]; kind = :gauss, fwhm_fs = 60.0, I_Wcm2 = I_Wcm2, n = 1.0)
    js = 400; jp = 5800
    amp = src_amp(1.0, 1.0, h)      # waveform() already carries E0
    if legacy
        # spatial-only initial condition: same peak field, Gaussian envelope in z, no carrier, no time dependence
        z = (0:N-1) .* h; zc = 15.0 - 0 * h
        E0 = [i < zLN[1] ? las.E0 * exp(-((z[i] - 8.0) / 3.0)^2) : 0.0 for i in 1:N]
        set_state!(st, E0, -E0)            # right-going in vacuum (H = -E for dH/dt = dE/dz)
        s = t -> 0.0
    else
        s = t -> amp * waveform(las, t)
    end
    nsteps = round(Int, (las.t0 + 2las.T + (zLN[2] - js) * h * 2.3 + 5) / st.dt)
    ser = drive!(st, s, js, jp, nsteps)
    ser, st.dt, las
end
pA = plot(; yscale = :log10, xlabel = "frequency / f_pump", ylabel = "|E(f)| at output", title = "LiNbO3 30 um, 60 fs Nd:YAG", xlims = (0, 4))
say("  intensity scan (output spectrum peaks at f, 2f, 3f):")
Is = [1e9, 3e9, 1e10, 3e10, 1e11]
H1 = Float64[]; H2 = Float64[]; H3 = Float64[]
for I in Is
    ser, dt, las = runA(I)
    f, S = spectrum(ser, dt)
    pk(fc) = maximum(S[(f .> (fc - 0.25) * f1) .& (f .< (fc + 0.25) * f1)])
    push!(H1, pk(1)); push!(H2, pk(2)); push!(H3, pk(3))
    say(@sprintf("    I = %.0e W/cm^2: |E(f)| %.3e  |E(2f)|/|E(f)| %.3e  |E(3f)|/|E(f)| %.3e", I, H1[end], H2[end] / H1[end], H3[end] / H1[end]))
    I in (1e9, 1e11) && plot!(pA, f ./ f1, S .+ 1e-30; label = @sprintf("laser %.0e W/cm^2", I))
end
sl(y) = (lx = log.(Is); ly = log.(y); (sum((lx .- mean(lx)) .* (ly .- mean(ly))) / sum((lx .- mean(lx)) .^ 2)))
say(@sprintf("  power-law slopes vs intensity (field amplitudes): fundamental %.3f (theory 0.5), SH %.3f (theory 1.0), TH %.3f (theory 1.5)",
             sl(H1), sl(H2), sl(H3)))
serL, dtL, _ = runA(1e11; legacy = true)
fL, SL = spectrum(serL, dtL)
plot!(pA, fL ./ f1, SL .+ 1e-30; label = "legacy: spatial-only pulse (no carrier)", ls = :dash)
SLn = SL ./ maximum(SL)
say(@sprintf("  legacy spatial-only pulse: spectral weight above 0.5 f_pump = %.2e of total (no carrier -> no harmonics at 2f, 3f)",
             sum(SL[fL .> 0.5f1] .^ 2) / sum(SL .^ 2)))
savefig(pA, joinpath(OUT, "A_harmonics.png"))

# =============================================================================== B
say("\n== B. SHG 1064 -> 532 nm in LiNbO3 (d33), CW pump 1 GW/cm^2: Maker fringes and QPM ==")
n1 = real(refindex(LN, 1.064)); n2 = real(refindex(LN, 0.532))
Δk = 2π / 0.532 * (n2 - n1)            # = 2k1 - k2 magnitude (k2 - 2k1)
Lc = π / Δk
say(@sprintf("  n(1064) = %.5f, n(532) = %.5f, coherence length Lc = lambda/(4 dn) = %.4f um", n1, n2, Lc))
function runB(; qpm = false, Lslab = 24.0, I = 1e9)
    hB = 0.008; z0 = 6.0; NB = round(Int, (z0 + Lslab + 6) / hB)
    LNp = Material(name = "LN+", eps_inf = LN.eps_inf, poles = LN.poles, chi2 = LN.chi2)
    LNm = Material(name = "LN-", eps_inf = LN.eps_inf, poles = LN.poles, chi2 = -LN.chi2)
    zz = (0:NB-1) .* hB
    matB = [z0 <= zz[i] <= z0 + Lslab ? (qpm && isodd(floor(Int, (zz[i] - z0) / Lc)) ? 3 : 2) : 1 for i in 1:NB]
    st = NLMaxwell1D(NB, hB, [vac, LNp, LNm], matB; scheme = :compact4, npml = 80)
    las = LaserSource(U, LASERS[:NdYAG]; kind = :cw, I_Wcm2 = I, n = 1.0, ramp_periods = 15)
    js = 120; amp = src_amp(1.0, 1.0, hB)   # waveform() carries E0
    ω1 = 2π * f1; ω2 = 2ω1
    Tss = las.T * 2.5 + (Lslab * 2.3 + z0 + 6) + 10
    nper = 20; Tw = nper / f1
    n0 = round(Int, Tss / st.dt); nw = round(Int, Tw / st.dt)
    A1 = zeros(ComplexF64, NB); A2 = zeros(ComplexF64, NB); B1 = zeros(ComplexF64, NB); B2 = zeros(ComplexF64, NB)
    for n in 1:(n0 + nw)
        ts = st.t + st.dt / 2
        ST(st; src = (js, amp * waveform(las, ts)))
        if n > n0
            c1 = cis(ω1 * st.t) * st.dt * 2 / Tw; c2 = cis(ω2 * st.t) * st.dt * 2 / Tw
            d1 = cis(ω1 * (st.t - st.dt / 2)) * st.dt * 2 / Tw; d2 = cis(ω2 * (st.t - st.dt / 2)) * st.dt * 2 / Tw
            @inbounds for i in 2:NB
                A1[i] += st.E[i] * c1; A2[i] += st.E[i] * c2
                Hn = (st.H[i-1] + st.H[i]) / 2               # H at node i (H_k lives at z_{k+1/2})
                B1[i] += Hn * d1; B2[i] += Hn * d2
            end
        end
    end
    # forward-going part in LN: e^{i(kz - wt)} has H = -n E  ->  E_fwd = (E - H/n)/2 (node average of H
    # carries a factor cos(k h/2), corrected)
    k1h = 2π * n1 / 1.064 * hB; k2h = 2π * n2 / 0.532 * hB
    F1 = (A1 .- B1 ./ (n1 * cos(k1h / 2))) ./ 2; F2 = (A2 .- B2 ./ (n2 * cos(k2h / 2))) ./ 2
    zz, F1, F2, z0, las, A2
end
zz, A1, A2, z0, las, A2tot = runB()
say(@sprintf("  (fields split into forward/backward waves with E and H: total |E(2w)| max %.3e includes the SH reflected at the exit face, r = %.3f)", maximum(abs.(A2tot[(zz .> z0) .& (zz .< z0 + 24)])), (n2 - 1) / (n2 + 1)))
inLN = (zz .> z0 + 0.3) .& (zz .< z0 + 24 - 0.3)
A1m = mean(abs.(A1[inLN]))
ω2 = 2 * 2π * f1
Kth = ω2 * LN.chi2 * A1m^2 / (4n2)
# analytic undepleted (forward SH grows from 0 at the entrance; the free+driven waves beat with period 2 Lc)
th(z) = Kth * abs(2sin(Δk * (z - z0) / 2) / Δk)
fringe = abs.(A2[inLN]); zl = zz[inLN]
# remove the small reflected/backward SH ripple by comparing peak values
say(@sprintf("  pump amplitude in LN |A1| = %.4e (normalised, 1 = 1 V/nm) -> %.3e V/m (target %.3e V/m incl. Fresnel t = %.3f)",
             A1m, A1m * U.Eu, field_from_intensity(1e9, 1.0) * 2 / (1 + n1), 2 / (1 + n1)))
say(@sprintf("  Maker fringe: FDTD max|A2| = %.4e, analytic 2K/dk = %.4e (ratio %.3f);", maximum(fringe), 2Kth / Δk, maximum(fringe) / (2Kth / Δk)))
# fringe period from the zeros
mins = [zl[i] for i in 2:length(zl)-1 if fringe[i] < fringe[i-1] && fringe[i] <= fringe[i+1] && fringe[i] < 0.2maximum(fringe)]
mins = [m for (k, m) in enumerate(mins) if k == 1 || m - mins[k-1] > Lc]
per = length(mins) >= 2 ? mean(diff(mins)) : NaN
say(@sprintf("  fringe period (FDTD) %.4f um vs 2 Lc = %.4f um (rel. err %.2e)", per, 2Lc, abs(per - 2Lc) / (2Lc)))
zq, A1q, A2q, _, _, _ = runB(qpm = true)
fq = abs.(A2q[inLN]); A1qm = mean(abs.(A1q[inLN]))
slope = (fq[end-50] - fq[50]) / (zl[end-50] - zl[50])
say(@sprintf("  QPM (period 2Lc): SH grows monotonically; mean growth %.4e /um vs analytic (2/pi) K = %.4e /um (ratio %.3f); |A2(L)| = %.3e",
             slope, 2 / π * ω2 * LN.chi2 * A1qm^2 / (4n2), slope / (2 / π * ω2 * LN.chi2 * A1qm^2 / (4n2)), fq[end]))
say(@sprintf("  SH conversion after 24 um: phase-mismatched %.2e, QPM %.2e (intensity ratio |A2|^2 n2/|A1|^2 n1)",
             fringe[end]^2 * n2 / (A1m^2 * n1), fq[end]^2 * n2 / (A1qm^2 * n1)))
pB = plot(zl .- z0, fringe; label = "FDTD, bulk LN (Maker fringes)", xlabel = "z in crystal (um)", ylabel = "|E(2w)| (V/nm)", lw = 2)
plot!(pB, zl .- z0, th.(zl); ls = :dash, label = "undepleted analytic")
plot!(pB, zl .- z0, fq; lw = 2, label = "FDTD, periodically poled (QPM)")
plot!(pB, zl .- z0, 2 / π * ω2 * LN.chi2 * A1qm^2 / (4n2) .* (zl .- z0); ls = :dash, label = "QPM analytic (2/pi) K z")
savefig(pB, joinpath(OUT, "B_shg_qpm.png"))

# =============================================================================== C
say("\n== C. discrete energy (periodic, compact4, lossless single Lorentz pole + strong Kerr) ==")
function energy_run(kerr; damping = 0.0, nsteps = 20000, chi2 = 0.0)
    m = Material(name = "test", eps_inf = 2.25, poles = [lorentz(3.0, 1.0, damping)], chi3 = 0.05, chi2 = chi2)
    Nn = 256; hh = 10.0 / Nn
    st = NLMaxwell1D(Nn, hh, [m], ones(Int, Nn); scheme = :compact4, periodic = true, courant = 0.5, kerr = kerr)
    z = (0:Nn-1) .* hh
    set_state!(st, 1.5 .* exp.(-((z .- 5) ./ 0.8) .^ 2) .* cos.(2π .* z ./ 1.25), zeros(Nn))
    W = Float64[]
    for n in 1:nsteps
        Ue = electric_energy(st); Ho = copy(st.H)
        ST(st)
        push!(W, Ue + magnetic_cross(st, Ho))
    end
    W
end
We = energy_run(:energy); Wp = energy_run(:pointwise); Wd = energy_run(:energy; damping = 0.05); W2 = energy_run(:energy; chi2 = 0.15)
rd(W) = maximum(abs.(W .- W[1])) / W[1]
say(@sprintf("  energy-conserving Kerr law: max |W^n - W^0|/W^0 over 2e4 steps = %.2e  (round-off)", rd(We)))
say(@sprintf("  pointwise Kerr law (D = D(E)):                                  = %.2e", rd(Wp)))
say(@sprintf("  with chi2 = 0.15 added (energy law for chi3, pointwise chi2):    = %.2e  (O(dt^2) defect, cubic energy)", rd(W2)))
say(@sprintf("  damped pole (delta = 0.05): W monotone non-increasing: %s, W_end/W_0 = %.4f",
             all(diff(Wd) .<= 1e-13 * Wd[1]), Wd[end] / Wd[1]))
pC = plot(abs.(We .- We[1]) ./ We[1] .+ 1e-17; yscale = :log10, label = "energy-conserving Kerr", xlabel = "step", ylabel = "|W^n - W^0|/W^0")
plot!(pC, abs.(Wp .- Wp[1]) ./ Wp[1] .+ 1e-17; label = "pointwise Kerr")
plot!(pC, abs.(W2 .- W2[1]) ./ W2[1] .+ 1e-17; label = "+ chi2 (pointwise)")
savefig(pC, joinpath(OUT, "C_energy.png"))

# =============================================================================== D
say("\n== D. dynamical-systems prediction of the nonlinear phase velocity (single-pole kink model) ==")
kp = KinkParams(eps_inf = 2.25, eps_s = 5.25, beta = 0.15, gamma = 0.05, omega_a = 1.0, omega_b = 0.0, c = 1.0)
ωd = 0.5
"orbit through (0, W0) at speed v: spatial period and amplitude"
function orbit_period(v, W0)
    cb = ContinuousCallback((u, t, i) -> u[1], terminate!; affect_neg! = nothing)
    sol = solve(ODEProblem((du, u, p, t) -> kink_dim_rhs!(du, u, v, t, kp), [0.0, W0], (0.0, 200.0)), Vern9();
                reltol = 1e-12, abstol = 1e-12, callback = cb)
    Λ = sol.t[end]; ts = range(0, Λ; length = 2000)
    Es = [sol(t)[1] for t in ts]
    # amplitude of the fundamental Fourier component of E(xi)
    a1 = 2 * abs(sum(Es[1:end-1] .* cis.(-2π .* ts[1:end-1] ./ Λ))) / (length(ts) - 1)
    Λ, a1
end
"W0 such that the orbit at speed v has fundamental Fourier amplitude a (bisection)"
function W0_for(v, a)
    lo, hi = 1e-4, 1.0
    for _ in 1:45
        mid = (lo + hi) / 2; _, am = orbit_period(v, mid)
        am < a ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2
end
"residual: temporal frequency 2 pi v / Lambda of the amplitude-a orbit minus the drive frequency"
resid(v, a) = 2π * v / orbit_period(v, W0_for(v, a))[1] - ωd
"for a fundamental amplitude a, the speed v at which the orbit has temporal frequency ωd (secant)"
function v_of_amp(a)
    v0 = vlin - 2e-4; v1 = vlin + 2e-4; g0 = resid(v0, a); g1 = resid(v1, a)
    for _ in 1:12
        v2 = v1 - g1 * (v1 - v0) / (g1 - g0); v0, g0 = v1, g1; v1 = v2; g1 = resid(v1, a)
        abs(g1) < 1e-11 && break
    end
    v1
end
mK = Material(name = "kink", eps_inf = 2.25, poles = [lorentz(3.0, 1.0)], chi2 = 0.15, chi3 = 0.05)
nlin = real(sqrt(epsilon(mK, ωd))) ; vlin = 1 / nlin
function measured_v(Ain)
    hD = 0.02; ND = 3000
    st = NLMaxwell1D(ND, hD, [mK], ones(Int, ND); scheme = :compact4, npml = 150, courant = 0.5)
    js = 200; amp = src_amp(Ain, nlin, hD)
    Tr = 40.0; nsteps = round(Int, (Tr + 60 * 2.5 + 60) / st.dt)
    nw = round(Int, 4 * 2π / ωd / st.dt)
    A = zeros(ComplexF64, ND)
    for n in 1:nsteps
        ts = st.t + st.dt / 2
        ST(st; src = (js, amp * 0.5 * (1 + tanh((ts - Tr / 2) / (Tr / 6))) * sin(ωd * ts)))
        if n > nsteps - nw
            c = cis(ωd * st.t) * st.dt
            @inbounds for i in 1:ND; A[i] += st.E[i] * c; end
        end
    end
    sel = 400:1600
    ph = angle.(A[sel]); for i in 2:length(ph); while ph[i] - ph[i-1] > π; ph[i] -= 2π; end; while ph[i] - ph[i-1] < -π; ph[i] += 2π; end; end
    zs = (collect(sel) .- 1) .* hD
    k = sum((zs .- mean(zs)) .* (ph .- mean(ph))) / sum((zs .- mean(zs)) .^ 2)
    amp_meas = mean(abs.(A[sel])) * 2 / (nw * st.dt)
    ωd / abs(k), amp_meas
end
say(@sprintf("  medium: eps_inf 2.25, Lorentz chi=3 w0=1, chi2(beta)=0.15, chi3(gamma)=0.05; drive w = %.2f; linear v = 1/n(w) = %.6f", ωd, vlin))
vs_m = Float64[]; vs_p = Float64[]; as = Float64[]
for Ain in (0.02, 0.15, 0.3, 0.45)
    vm, am = measured_v(Ain)
    vp = v_of_amp(am)
    push!(vs_m, vm); push!(vs_p, vp); push!(as, am)
    say(@sprintf("    drive amp %.2f -> wave amplitude %.4f: PDE phase velocity %.6f | kink-orbit prediction %.6f | linear %.6f | (v-vlin): PDE %.2e, ODE %.2e",
                 Ain, am, vm, vp, vlin, vm - vlin, vp - vlin))
end
pD = plot(as, vs_m .- vlin; marker = :o, label = "driven PDE (laser forcing)", xlabel = "fundamental amplitude", ylabel = "v - v_linear",
          title = "nonlinear phase velocity")
plot!(pD, as, vs_p .- vlin; marker = :s, ls = :dash, label = "travelling-wave ODE orbit family")
savefig(pD, joinpath(OUT, "D_phase_velocity.png"))
close(lg)
