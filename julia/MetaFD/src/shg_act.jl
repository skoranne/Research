# Second-harmonic generation as an activation function (add-on, not part of the MetaFD module).
# `using MetaFD; include fdtd2d_te.jl, pic2d.jl, pic_trans.jl (pic_tip_mode), then this file`.
#
# A poled lithium niobate guide with light at w (field a) and at 2w (field b), fields in sqrt(W), phases chosen so that both are real:
#     da/dz = -G a b,   db/dz = G a^2,   G = sqrt(eta),  eta = normalised efficiency (1/(W cm^2))
# In u = G L a, v = G L b (power unit P0 = 1/(eta L^2)) and s = z/L in [0, 1]:  u' = -u v, v' = u^2, U^2 = u^2 + v^2 constant,
#     v(1) = U tanh(U + atanh(v0/U)).                                                                            (*)
# No light at 2w at the input: v = u tanh(u). Hence, exactly,
#     SiLU(y) = y / (1 + exp(-y)) = y/2 + (y/2) tanh(y/2) = u + v   with u = y/2,
# the sigmoid-weighted unit of present language models is the input plus the second harmonic it makes. For small u, v = u^2: the
# square of the ReLU^2 unit of the ternary engine (the sign of the input gates it). With a bias at w and the signal at 2w, (*)
# approximates ReLU (the arrangement of Li et al., Nanophotonics 2022): one sign of the signal is amplified, the other depleted.
#
# Lengths um unless the name says cm; wavelengths um; powers W; energies J.
using LinearAlgebra, Printf
using MetaFD: NLMaxwell1D, Material, sellmeier_LN, lithium_niobate, Units, chi2_norm, chi3_norm

const SHGA_D33 = 25.2                 # pm/V, the value of the other lithium niobate work here; 19.5 is the low literature value
const SHGA_HC = 6.62607015e-34 * 299_792_458.0
silu(y) = y / (1 + exp(-y))
relu(y) = max(y, zero(y))

"Extraordinary index of congruent LiNbO3 at wavelength lam (um) and temperature T (C), Jundt, Opt. Lett. 22, 1553 (1997)."
function shga_ne(lam, T = 24.5)
    f = (T - 24.5) * (T + 570.82)
    sqrt(5.35583 + 4.629e-7f + (0.100473 + 3.862e-8f) / (lam^2 - (0.20692 - 0.89e-8f)^2) + (100 + 2.657e-5f) / (lam^2 - 11.34927^2) - 1.5334e-2 * lam^2)
end

# ---------------------------------------------------------------- transfer curves
"""shga_out(u, v0 = 0) -> v at the output of a lossless, phase-matched guide, equation (*): the field at 2w for inputs u at w and v0 at 2w."""
function shga_out(u, v0 = 0.0)
    U = hypot(u, v0); U == 0 && return 0.0
    abs(v0) >= U && return float(v0)
    U * tanh(U + atanh(v0 / U))
end

"""shga_cmt(u0, v0; delta, bow, l1, l2, n) -> (u, v) complex: the same with phase mismatch delta = (2 k1 - k2 + 2 pi/period) L and power loss
exponents l = alpha L at w and at 2w; RK4 with n steps.  u' = -v conj(u) e^{-i p} - l1/2 u,  v' = u^2 e^{i p} - l2/2 v,
p(s) = delta s + bow (s^2 - s)/2: `bow` is the change of the mismatch (times L) from one end of the guide to the other, with zero mean."""
function shga_cmt(u0, v0 = 0.0; delta = 0.0, bow = 0.0, l1 = 0.0, l2 = 0.0, n::Int = 400)
    p(s) = delta * s + bow * (s^2 - s) / 2
    f(s, u, v) = (e = cis(p(s)); (-v * conj(u) * conj(e) - l1 / 2 * u, u^2 * e - l2 / 2 * v))
    u = complex(float(u0)); v = complex(float(v0)); h = 1 / n
    for k in 0:n-1
        s = k * h
        a1, b1 = f(s, u, v); a2, b2 = f(s + h / 2, u + h / 2 * a1, v + h / 2 * b1)
        a3, b3 = f(s + h / 2, u + h / 2 * a2, v + h / 2 * b2); a4, b4 = f(s + h, u + h * a3, v + h * b3)
        u += h / 6 * (a1 + 2a2 + 2a3 + a4); v += h / 6 * (b1 + 2b2 + 2b3 + b4)
    end
    u, v
end

"""shga_domains(u0, periods; n) -> (u, v): the lossless guide with every domain resolved (square wave of the sign of chi2, `periods` periods over the
length) instead of the average 2/pi: the difference from shga_out is the action of the harmonic on the pump inside each domain, of order 1/periods^2."""
function shga_domains(u0, periods::Int; n::Int = 40)
    D = 2π * periods; u = complex(float(u0)); v = 0.0im; h = 1 / (2n * periods)
    for k in 0:2n*periods-1
        g = iseven(k ÷ n) ? π / 2 : -π / 2; f(s, u, v) = (e = cis(D * s); (-g * v * conj(u) * conj(e), g * u^2 * e)); s = k * h
        a1, b1 = f(s, u, v); a2, b2 = f(s + h / 2, u + h / 2 * a1, v + h / 2 * b1)
        a3, b3 = f(s + h / 2, u + h / 2 * a2, v + h / 2 * b2); a4, b4 = f(s + h, u + h * a3, v + h * b3)
        u += h / 6 * (a1 + 2a2 + 2a3 + a4); v += h / 6 * (b1 + 2b2 + 2b3 + b4)
    end
    u, v
end

"""shga_silu(y; delta, bow, l1, l2) -> SiLU made by a real guide: y/2 (taken off before the guide) + the quadrature of the harmonic that a
fixed local oscillator reads. The phase of the oscillator is set once, for small signals."""
shga_silu(y; kw...) = y / 2 + shga_read(y / 2, shga_lo(; kw...); kw...)
shga_lo(; kw...) = angle(shga_cmt(1e-3; kw...)[2])
shga_read(u, phi; kw...) = real(shga_cmt(u; kw...)[2] * cis(-phi))

"""shga_silu_error(ymax; ...) -> (err, gain): largest |error| of shga_silu over |y| <= ymax after the best single read-out gain (the error is even in y)."""
function shga_silu_error(ymax; n::Int = 41, kw...)
    ys = range(0, ymax; length = n); t = [silu(y) - y / 2 for y in ys]; phi = shga_lo(; kw...)
    m = [shga_read(y / 2, phi; kw...) for y in ys]
    e(g) = maximum(abs, g .* m .- t)                                  # convex in g
    lo, hi = 0.5, 4.0
    for _ in 1:60; a = lo + (hi - lo) / 3; b = hi - (hi - lo) / 3; e(a) < e(b) ? (hi = b) : (lo = a); end
    e((lo + hi) / 2), (lo + hi) / 2
end

"""shga_relu_fit(X) -> (err, bias, gain): bias field and read-out gain that bring gain * v(1) closest to relu(x) for signals x = v0 in
[-X, X]; err = largest error / X."""
function shga_relu_fit(X; n::Int = 201, biases = 0.02:0.01:2.0)
    xs = range(-X, X; length = n); best = (Inf, 0.0, 0.0)
    for c in biases
        v = [shga_out(c, x) for x in xs]
        for g in 0.3:0.01:1.5
            e = maximum(abs(g * v[i] - relu(xs[i])) for i in 1:n) / X
            e < best[1] && (best = (e, c, g))
        end
    end
    (err = best[1], bias = best[2], gain = best[3])
end

"""shga_square(umax, N0) -> (distortion, noise): the guide as a squarer, v = u tanh u against g u^2 on [0, umax], in units of the full
scale: largest error at the best g, and the shot noise (rms) of an ideal homodyne reading when a power P0 for one symbol is N0 photons at 2w."""
function shga_square(umax, N0; n::Int = 201)
    us = range(0, umax; length = n)[2:end]; v = [shga_out(u) for u in us]; fs = umax^2
    e(g) = maximum(abs.(g .* v .- us .^ 2)) / fs
    lo, hi = 1.0, 1 + umax^2
    for _ in 1:60; a = lo + (hi - lo) / 3; b = hi - (hi - lo) / 3; e(a) < e(b) ? (hi = b) : (lo = a); end
    g = (lo + hi) / 2
    e(g), g * 0.5 / sqrt(N0) / fs                                     # homodyne: rms of the amplitude is 1/2 in sqrt(photons)
end

# ---------------------------------------------------------------- the guide
"""shga_guide(w, t; lam, T, n_clad, h, half) -> NamedTuple: fully etched strip w x t of LiNbO3 in oxide, optic axis along the width, quasi-TE
modes at lam and lam/2 (semi-vectorial, extraordinary index in the core): neff at both, overlap area (um^2), eta (1/(W cm^2)) with first-order
poling, poling period (um)."""
function shga_guide(w, t; lam = 1.311, T = 24.5, n_clad = l -> pic_nsio2(l), h = 0.025, half = 1.4, d33 = SHGA_D33)
    m1 = pic_tip_mode(w, t; n_core = shga_ne(lam, T), n_clad = n_clad(lam), lam, h, half, pol = :te)
    m2 = pic_tip_mode(w, t; n_core = shga_ne(lam / 2, T), n_clad = n_clad(lam / 2), lam = lam / 2, h, half, pol = :te)
    cov(c, d) = clamp(min(c + h / 2, d / 2) - max(c - h / 2, -d / 2), 0.0, h) / h
    ov = sum(m1.E[i, j]^2 * m2.E[i, j] * cov(m1.xs[i], w) * cov(m1.ys[j], t) for i in eachindex(m1.xs), j in eachindex(m1.ys)) * h^2
    A = (sum(abs2, m1.E) * h^2)^2 * (sum(abs2, m2.E) * h^2) / ov^2
    (n1 = m1.neff, n2 = m2.neff, area = A, eta = shga_eta(lam, m1.neff, m2.neff, A; d33), period = lam / 2 / (m2.neff - m1.neff), nodeless = m1.nodeless && m2.nodeless)
end
"Fused silica (Malitson 1965)."
pic_nsio2(l) = sqrt(1 + 0.6961663l^2 / (l^2 - 0.0684043^2) + 0.4079426l^2 / (l^2 - 0.1162414^2) + 0.8974794l^2 / (l^2 - 9.896161^2))
"""shga_eta(lam, n1, n2, area; d33, qpm) -> normalised efficiency in 1/(W cm^2): 8 pi^2 (qpm d33)^2 / (eps0 c n1^2 n2 lam^2 area)."""
shga_eta(lam, n1, n2, area; d33 = SHGA_D33, qpm = 2 / π) = 8π^2 * (qpm * d33 * 1e-12)^2 / (MetaFD.EPS0 * MetaFD.C0 * n1^2 * n2 * (lam * 1e-6)^2 * area * 1e-12) * 1e-4

"""shga_mismatch(w, t; lam, T, ...) -> k2 - 2 k1 in 1/um, the wave number the poling must supply."""
shga_mismatch(w, t; lam = 1.311, kw...) = (g = shga_guide(w, t; lam, kw...); 4π / lam * (g.n2 - g.n1))

"""shga_sensitivity(w, t; lam) -> derivatives of the mismatch (1/um) per nm of width, thickness and wavelength and per kelvin, and the
difference of the group delays of the two waves (ps/cm)."""
function shga_sensitivity(w, t; lam = 1.311, kw...)
    f(; dw = 0.0, dt = 0.0, dl = 0.0, dT = 0.0) = shga_mismatch(w + dw, t + dt; lam = lam + dl, T = 24.5 + dT, kw...)
    d(s; e...) = (f(; e...) - f(; (k => -v for (k, v) in e)...)) / (2s)
    ng(l, i) = (e = 0.002l; n(x) = (g = shga_guide(w, t; lam = i == 1 ? x : 2x, kw...); i == 1 ? g.n1 : g.n2); n(l) - l * (n(l + e) - n(l - e)) / (2e))
    g1 = ng(lam, 1); g2 = ng(lam / 2, 2)
    (dw = d(10; dw = 0.01), dt = d(10; dt = 0.01), dlam = d(2; dl = 0.002), dT = d(10; dT = 10.0), ng1 = g1, ng2 = g2, walkoff_ps_cm = (g2 - g1) / MetaFD.C0 * 1e10)
end

"""shga_delta_max(err; ymax, of = :delta) -> largest phase mismatch (rad; of = :bow: end-to-end change of it) at which SiLU over
|y| <= ymax stays within `err` after the gain correction."""
function shga_delta_max(err; ymax, of::Symbol = :delta)
    lo, hi = 0.0, of == :bow ? 24.0 : 6.0
    for _ in 1:24; m = (lo + hi) / 2; shga_silu_error(ymax; (of => m,)...)[1] <= err ? (lo = m) : (hi = m); end
    lo
end

"""shga_energy(P0, tau; yrms) -> optical energy (J) at w in the guide for one SiLU: the mean of u^2 = y^2/4 in units of P0 for a time tau (s)."""
shga_energy(P0, tau; yrms) = yrms^2 / 4 * P0 * tau

# ---------------------------------------------------------------- chi2 FDTD of the transfer curve
"""shga_grid_index(m, lam, h, dt, scheme) -> index of a plane wave of vacuum wavelength lam on the grid of NLMaxwell1D (spatial operator, leapfrog,
Crank-Nicolson poles of the lossless material m). The period of the poling follows these indices: a grid that is matched to the crystal's
own index is detuned by its dispersion, an error that grows with the length."""
function shga_grid_index(m::Material, lam, h, dt, scheme::Symbol)
    s = MetaFD.STAGGERED[scheme]; w = 2π / lam; wt = 2 / dt * tan(w * dt / 2)
    eps = m.eps_inf + sum(p.a0 / (p.b0 - wt^2) for p in m.poles; init = 0.0); W = 2 / dt * sin(w * dt / 2) * sqrt(eps)
    K(k) = 2 / h * (s.a * sin(k * h / 2) + s.b / 3 * sin(3k * h / 2)) / (1 + 2s.α * cos(k * h))
    lo, hi = 0.0, 1.8 / h
    for _ in 1:80; k = (lo + hi) / 2; K(k) < W ? (lo = k) : (hi = k); end
    lo / w
end

"""
    shga_fdtd(A1, A2, phi2; periods, lam, ppw, d33, kerr, poled, scheme) -> (a1, a2, u, scale, L)

Plane waves in poled LiNbO3 (three Lorentz poles of the Zelmon index, NLMaxwell1D): peak fields (V/nm) A1 at w and A2 at 2w with phase phi2, a
poled length of `periods` periods, complex amplitudes a1, a2 behind it, demodulated over the last 24 periods of light. `u` = G L a for this
medium, so that |a2| * scale is the v of shga_out. `kerr = true` adds the Kerr effect of the crystal, `detune` changes the period.
"""
function shga_fdtd(A1, A2 = 0.0, phi2 = 0.0; periods = 8, lam = 1.311, ppw = 16, d33 = SHGA_D33, kerr = false, poled = true, scheme = :compact4, detune = 0.0)
    ln = lithium_niobate(:e); n1 = sellmeier_LN(lam); n2 = sellmeier_LN(lam / 2); w = 2π / lam
    c2 = chi2_norm(Units(), d33); c3 = kerr ? ln.chi3 : 0.0
    h = lam / 2 / n2 / ppw; dt = 0.9 / MetaFD.stability_rho(MetaFD.STAGGERED[scheme]) * h
    per = lam / 2 / (shga_grid_index(ln, lam / 2, h, dt, scheme) - shga_grid_index(ln, lam, h, dt, scheme)) * (1 + detune); L = periods * per
    npml = 60; zs0 = 2.0; z0 = 4.0; Lt = z0 + L + 4.0
    N = round(Int, Lt / h) + 2npml; z(i) = (i - 1 - npml) * h
    mk(c, k) = Material(name = "LN", eps_inf = ln.eps_inf, poles = ln.poles, chi2 = c, chi3 = k)
    dom(x) = !(z0 <= x < z0 + L) ? 1 : (!poled || isodd(floor(Int, (x - z0) / (per / 2) + 1e-9))) ? 3 : 2
    st = NLMaxwell1D(N, h, [mk(0.0, 0.0), mk(c2, c3), mk(poled ? -c2 : c2, c3)], [dom(z(i)) for i in 1:N]; scheme, npml, dt)
    is = round(Int, zs0 / h) + 1 + npml; ip = round(Int, (z0 + L + 2) / h) + 1 + npml
    ramp = 20.0; nw = ceil(Int, 24lam / st.dt); nst = ceil(Int, (2ramp + 2.6Lt + 24lam) / st.dt); a1 = 0.0im; a2 = 0.0im; W = 0.0
    for k in 1:nst
        env = st.t < ramp ? sinpi(st.t / (2ramp))^2 : 1.0
        MetaFD.step!(st; src = (is, 2env / h * (n1 * A1 * sin(w * st.t) + n2 * A2 * sin(2w * st.t + phi2))))
        if k > nst - nw
            g = sinpi((k - nst + nw) / nw)^2; W += g; a1 += g * st.E[ip] * cis(w * st.t); a2 += g * st.E[ip] * cis(2w * st.t)
        end
    end
    G = w * c2 * (poled ? 2 / π : 1.0) / 2                             # da2/dz = G/n2 a1^2, power flux n |a|^2
    (a1 = 2a1 / W, a2 = 2a2 / W, u = G / sqrt(n1 * n2) * L * A1, scale = G / n1 * L, L = L, fails = st.newton_fail)
end
