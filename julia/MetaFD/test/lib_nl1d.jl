# Helpers for t_nl1d.jl (1D nonlinear dispersive Maxwell, src/nlmaxwell1d.jl). Included once per process.
using LinearAlgebra, Statistics

"""Amplification matrix of one `step!` restricted to the periodic Fourier mode m (E, F, J ∝ cos kx at nodes,
H ∝ sin k(x+h/2) at half nodes). Returns (M, dt, k') with k' the scheme's modified wavenumber."""
function nl1d_mode_matrix(mat::Material, N, h, m; scheme = :compact4, courant = 0.5)
    st = NLMaxwell1D(N, h, [mat], ones(Int, N); scheme = scheme, periodic = true, courant = courant)
    x = (0:N-1) .* h; k = 2π * m / (N * h)
    c = cos.(k .* x); s = sin.(k .* (x .+ h / 2))
    np = length(mat.poles); nd = length(mat.debye); nv = 2 + 2np + nd
    pr(a, b) = 2 * sum(a .* b) / N
    M = zeros(nv, nv)
    for j in 1:nv
        v = zeros(nv); v[j] = 1
        F = zeros(size(st.F)); J = zeros(size(st.J)); st.Pd .= 0
        for p in 1:np; F[p, :] = v[2+p] .* c; J[p, :] = v[2+np+p] .* c; end
        for p in 1:nd; st.Pd[p, :] = v[2+2np+p] .* c; end
        set_state!(st, v[1] .* c, v[2] .* s; P = F, Jp = J)
        MetaFD.step!(st)
        M[:, j] = [pr(st.E, c); pr(st.H, s); [pr(st.F[p, :], c) for p in 1:np]; [pr(st.J[p, :], c) for p in 1:np];
                   [pr(st.Pd[p, :], c) for p in 1:nd]]
    end
    M, st.dt, modified_wavenumber(STAGGERED[scheme], k * h) / h
end

"""Fully discrete dispersion residual of the leapfrog + Crank–Nicolson ADE scheme for the eigenvalue λ = e^{-iω dt}:
ε(ω̃) (2 sin(ω dt/2)/dt)^2 - k'^2 with the bilinear frequency ω̃ = (2/dt) tan(ω dt/2). Relative to k'^2."""
function nl1d_disp_residual(mat, λ, dt, kp)
    ω = -log(complex(λ)) / (im * dt)
    ωt = 2 / dt * tan(ω * dt / 2)
    abs(epsilon(mat, ωt) * (2 * sin(ω * dt / 2) / dt)^2 - kp^2) / kp^2, ω
end

"""Right-moving pulse E = f(z - t/n), H = -n f in a uniform periodic dielectric; returns max |E - exact| at T.
dt = ν h (h/h0) so that the O(dt^2) leapfrog error is O(h^4) and the spatial order is visible."""
function nl1d_pulse_error(N; scheme = :compact4, n = 1.5, T = 2.0, h0 = 1 / 16, ν0 = 0.4, dt_h2 = true)
    L = 4.0; h = L / N
    f(z) = exp(-((mod(z, L) - 2) / 0.35)^2) + 0.0 * z
    dt0 = dt_h2 ? ν0 * h * (h / h0) : ν0 * h
    nst = ceil(Int, T / dt0); dt = T / nst
    st = NLMaxwell1D(N, h, [Material(eps_inf = n^2)], ones(Int, N); scheme = scheme, periodic = true, dt = dt)
    z = (0:N-1) .* h; v = 1 / n
    set_state!(st, f.(z), -n .* f.(z .+ h / 2 .+ v * dt / 2))
    for _ in 1:nst; MetaFD.step!(st); end
    maximum(abs.(st.E .- f.(z .- v * T)))
end

"""CW soft source (tanh ramp) in an open (CPML) domain; returns DFT complex amplitudes of E at the harmonics `ms`
of f (E ≈ Re[A e^{-i m ω t}]) at every node, and the final state. Launched amplitude E0 in index nsrc."""
function nl1d_cw(mats, mat, h; f = 1.0, E0 = 0.05, nsrc = 1.0, js = 60, npml = 40, ms = (1,), courant = nothing,
                 nper = 10, scheme = :compact4, kerr = :pointwise)
    N = length(mat)
    st = NLMaxwell1D(N, h, mats, mat; scheme = scheme, npml = npml, courant = courant, kerr = kerr)
    ω = 2π * f; amp = 2nsrc * E0 / h
    Tr = 8 / f
    Tss = 2Tr + 2.5 * N * h + 10
    n0 = round(Int, Tss / st.dt); nw = round(Int, (nper / f) / st.dt)
    A = [zeros(ComplexF64, N) for _ in ms]
    for n in 1:(n0 + nw)
        ts = st.t + st.dt / 2
        MetaFD.step!(st; src = (js, amp * 0.5 * (1 + tanh((ts - Tr) / (Tr / 4))) * sin(ω * ts)))
        if n > n0
            for (q, m) in enumerate(ms)
                A[q] .+= st.E .* (cis(m * ω * st.t) * 2 / nw)
            end
        end
    end
    A, st
end

"""Fresnel coefficients (|r|, |t|) at a vacuum | eps = n^2 interface (node-based material step) from two CW runs
(with and without the interface). λ = 1."""
function nl1d_fresnel(h; n = 2.0)
    N = round(Int, 12 / h); js = round(Int, 1.2 / h); np = round(Int, 0.8 / h)
    mats = [Material(), Material(eps_inf = n^2)]
    A, _ = nl1d_cw(mats, [i < N ÷ 2 ? 1 : 2 for i in 1:N], h; js = js, npml = np)
    Ar, _ = nl1d_cw(mats, ones(Int, N), h; js = js, npml = np)
    a = round(Int, 2 / h):round(Int, 5 / h); b = round(Int, 7 / h):round(Int, 10.4 / h)
    E0 = mean(abs.(Ar[1][a]))
    mean(abs.(A[1][a] .- Ar[1][a])) / E0, mean(abs.(A[1][b])) / E0, E0
end

"""LiNbO3 1064 -> 532 nm SHG as scripts/07_nonlinear_1d.jl section B (h = 8 nm, compact4, CW 1 GW/cm^2), slab length
Lslab. Returns z, forward fundamental / SH amplitudes, z0, Δk, n1, n2, Lc."""
function nl1d_ln_shg(; qpm = false, Lslab = 24.0, I = 1e9)
    U = Units(); LN = lithium_niobate(:e; u = U); vac = Material(name = "vac")
    f1 = freq_norm(U, LASERS[:NdYAG].λnm)
    n1 = real(refindex(LN, 1.064)); n2 = real(refindex(LN, 0.532))
    Δk = 2π / 0.532 * (n2 - n1); Lc = π / Δk
    hB = 0.008; z0 = 6.0; NB = round(Int, (z0 + Lslab + 6) / hB)
    LNp = Material(name = "LN+", eps_inf = LN.eps_inf, poles = LN.poles, chi2 = LN.chi2)
    LNm = Material(name = "LN-", eps_inf = LN.eps_inf, poles = LN.poles, chi2 = -LN.chi2)
    zz = (0:NB-1) .* hB
    matB = [z0 <= zz[i] <= z0 + Lslab ? (qpm && isodd(floor(Int, (zz[i] - z0) / Lc)) ? 3 : 2) : 1 for i in 1:NB]
    st = NLMaxwell1D(NB, hB, [vac, LNp, LNm], matB; scheme = :compact4, npml = 80)
    las = LaserSource(U, LASERS[:NdYAG]; kind = :cw, I_Wcm2 = I, n = 1.0, ramp_periods = 15)
    js = 120; amp = 2 / hB
    ω1 = 2π * f1; ω2 = 2ω1
    Tss = las.T * 2.5 + (Lslab * 2.3 + z0 + 6) + 10
    Tw = 20 / f1
    n0 = round(Int, Tss / st.dt); nw = round(Int, Tw / st.dt)
    A1 = zeros(ComplexF64, NB); A2 = zeros(ComplexF64, NB); B1 = zeros(ComplexF64, NB); B2 = zeros(ComplexF64, NB)
    for n in 1:(n0 + nw)
        ts = st.t + st.dt / 2
        MetaFD.step!(st; src = (js, amp * waveform(las, ts)))
        if n > n0
            c1 = cis(ω1 * st.t) * st.dt * 2 / Tw; c2 = cis(ω2 * st.t) * st.dt * 2 / Tw
            d1 = cis(ω1 * (st.t - st.dt / 2)) * st.dt * 2 / Tw; d2 = cis(ω2 * (st.t - st.dt / 2)) * st.dt * 2 / Tw
            @inbounds for i in 2:NB
                A1[i] += st.E[i] * c1; A2[i] += st.E[i] * c2
                Hn = (st.H[i-1] + st.H[i]) / 2
                B1[i] += Hn * d1; B2[i] += Hn * d2
            end
        end
    end
    k1h = 2π * n1 / 1.064 * hB; k2h = 2π * n2 / 0.532 * hB
    F1 = (A1 .- B1 ./ (n1 * cos(k1h / 2))) ./ 2; F2 = (A2 .- B2 ./ (n2 * cos(k2h / 2))) ./ 2
    (z = zz, F1 = F1, F2 = F2, z0 = z0, Δk = Δk, n1 = n1, n2 = n2, Lc = Lc, ω2 = ω2, chi2 = LN.chi2, Lslab = Lslab)
end

"Discrete energy trace of scripts/07_nonlinear_1d.jl section C (periodic compact4, Lorentz + Kerr, courant 0.5)."
function nl1d_energy_trace(kerr; damping = 0.0, nsteps = 20000, chi2 = 0.0, scheme = :compact4)
    m = Material(name = "test", eps_inf = 2.25, poles = [lorentz(3.0, 1.0, damping)], chi3 = 0.05, chi2 = chi2)
    Nn = 256; hh = 10.0 / Nn
    st = NLMaxwell1D(Nn, hh, [m], ones(Int, Nn); scheme = scheme, periodic = true, courant = 0.5, kerr = kerr)
    z = (0:Nn-1) .* hh
    set_state!(st, 1.5 .* exp.(-((z .- 5) ./ 0.8) .^ 2) .* cos.(2π .* z ./ 1.25), zeros(Nn))
    W = Float64[]
    for _ in 1:nsteps
        Ue = electric_energy(st); Ho = copy(st.H)
        MetaFD.step!(st)
        push!(W, Ue + magnetic_cross(st, Ho))
    end
    W, st
end
nl1d_reldrift(W) = maximum(abs.(W .- W[1])) / W[1]
