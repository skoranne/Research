# Pair generation in a chi2 guide from classical 1D FDTD. Plain function in Main; needs only `using MetaFD`.
# A weak seed at the signal wavelength together with the pump makes an idler wave. Its photon number over that of the seed is sinh^2(g L), the same number as the mean number of pairs per mode that the pump makes
# from the vacuum without a seed (stimulated emission tomography), so a classical field solver measures the brightness of the quantum source.
"""chi2_pairs(; x, L, lp, ls, n) -> (fdtd, theory): pairs per mode. x = 2 d E_pump (normalised chi2 times the pump amplitude inside), L (um) the length, index n the same for all waves (stands for a poled, phase-matched
guide). The idler is read by a windowed Fourier sum over whole beat periods; what pump and seed alone leave in it is below 0.05 %."""
function chi2_pairs(; x = 0.01, L = 20.0, lp = 0.655, ls = 1.25, n = 2.2, ppw = 24, seed = 0.02)
    li = 1 / (1 / lp - 1 / ls); h = lp / n / ppw; np = 60; m = round(Int, L / h); N = 2np + 400 + m; i0 = np + 200; mats = [Material(name = "lin", eps_inf = n^2), Material(name = "chi2", eps_inf = n^2, chi2 = 1.0)]
    f0 = 1 / ls - 1 / li; Tw = 4 / abs(f0); iw = i0 + m + 60; w(l) = 2π / l
    function run(ap, as)
        st = MetaFD.NLMaxwell1D(N, h, mats, [i0 < i <= i0 + m ? 2 : 1 for i in 1:N]; npml = np); T1 = 40.0 + n * (L + 400h) + 20; T2 = T1 + Tw; c = zeros(ComplexF64, 2)
        while st.t < T2
            t = st.t + st.dt / 2; r = t < 40 ? sinpi(t / 80)^2 : 1.0; MetaFD.step!(st; src = (np + 40, 2n / h * r * (ap * sin(w(lp) * t) + as * sin(w(ls) * t))))
            st.t > T1 && (u = sinpi((st.t - T1) / Tw)^2 * 4 / Tw * st.dt; c[1] += u * st.E[iw] * cis(w(ls) * st.t); c[2] += u * st.E[iw] * cis(w(li) * st.t))
        end
        c
    end
    a, d = run(x, seed * x), run(0.0, seed * x)
    (fdtd = abs2(a[2]) / w(li) / (abs2(d[1]) / w(ls)), theory = sinh(sqrt(w(li) * w(ls)) * x * L / 2n)^2, idler = li)
end

"Poled lithium niobate guide in 1D (extraordinary index with its dispersion, sign of chi2 turned every half period): (h, N, np, first cell, cells, materials, material of each cell, period, index function)."
function poled_guide(L, lp, ls; ppw = 20)
    li = 1 / (1 / lp - 1 / ls); mt = lithium_niobate(:e; u = Units(), d_pmV = 0.0, n2 = 0.0); n(l) = sellmeier_LN(l, :e); per = 1 / (n(lp) / lp - n(ls) / ls - n(li) / li); h = lp / n(lp) / ppw; np = 60; m = round(Int, L / h); N = 2np + 300 + m; i0 = np + 150
    pl(s) = Material(name = "chi2", eps_inf = mt.eps_inf, poles = mt.poles, chi2 = s); (; li, n, per, h, np, i0, m, N, mats = [Material(name = "lin", eps_inf = mt.eps_inf, poles = mt.poles), pl(1.0), pl(-1.0)], dom = [i0 < i <= i0 + m ? (isodd(floor(Int, 2(i - i0) * h / per)) ? 3 : 2) : 1 for i in 1:N])
end
"""chi2_bogoliubov(; x, L, ...) -> (U2, V2, theory, idler): the two numbers of the transformation a_s -> U a_s + V a_i^+ from seeded runs of a poled lithium niobate guide: |U|^2 = growth of the seed's photon number, |V|^2 = photons made in the
idler for each photon of the seed. Quantum mechanics asks for |U|^2 - |V|^2 = 1 (the commutator; Manley and Rowe in classical terms): nothing in the solver puts it in. It holds only while no other process touches the signal: in a guide
without dispersion pump and signal also add up to other waves, and it fails."""
function chi2_bogoliubov(; x = 0.004, L = 100.0, lp = 0.655, ls = 1.25, seed = 0.01, ppw = 20)
    g = poled_guide(L, lp, ls; ppw); li = g.li; Tw = 12 / abs(1 / ls - 1 / li); iw = g.i0 + g.m + 60; w(l) = 2π / l; T1 = 80.0 + 2.4 * g.N * g.h; out = zeros(ComplexF64, 2, 3)
    Threads.@threads for k in 1:3                                                                                    # seed and pump, seed alone, pump alone
        ap, as = k == 2 ? 0.0 : x, k == 3 ? 0.0 : seed * x; st = MetaFD.NLMaxwell1D(g.N, g.h, g.mats, g.dom; npml = g.np)
        while st.t < T1 + Tw
            t = st.t + st.dt / 2; r = t < 60 ? sinpi(t / 120)^2 : 1.0; MetaFD.step!(st; src = (g.np + 40, 2 / g.h * r * (ap * g.n(lp) * sin(w(lp) * t) + as * g.n(ls) * sin(w(ls) * t))))
            st.t > T1 && (u = sinpi((st.t - T1) / Tw)^2 * 4 / Tw * st.dt; out[1, k] += u * st.E[iw] * cis(w(ls) * st.t); out[2, k] += u * st.E[iw] * cis(w(li) * st.t))
        end
    end
    fl(l, a) = abs2(a) * g.n(l) / w(l); S0 = fl(ls, out[1, 2]); (U2 = fl(ls, out[1, 1] - out[1, 3]) / S0, V2 = fl(li, out[2, 1] - out[2, 3]) / S0, theory = sinh(2 / π * sqrt(w(li) * w(ls) / (g.n(li) * g.n(ls))) * x * L / 2)^2, idler = li)
end
"""chi2_jsa(; L, fwhm, ...) -> (J, fs, fi, period): joint spectral amplitude of the pairs that a pump PULSE makes in a poled lithium niobate guide (material dispersion of the extraordinary index, first-order poling), by stimulated emission
tomography with the 1D nonlinear solver: a weak continuous seed at each signal frequency fs, the spectrum of the idler pulse that comes out at the frequencies fi (1/um). J[signal, idler] is a complex amplitude per photon.
fwhm: length of the pump pulse (um of c t, intensity). span: half range of frequencies in units of the pump's spectral FWHM. The run without pump is subtracted."""
function chi2_jsa(; L = 100.0, fwhm = 30.0, lp = 0.655, ls = 1.25, ns = 17, span = 1.5, ppw = 20, x = 0.002, seed = 0.02)
    (; li, n, per, h, np, i0, m, N, mats, dom) = poled_guide(L, lp, ls; ppw)
    bw = 2log(2) / (π * fwhm); fs = [1 / ls + u * bw for u in range(-span, span; length = ns)]; fi = [1 / li + u * bw for u in range(-span, span; length = ns)]; ng(l) = n(l) - l * (n(l + 1e-4) - n(l - 1e-4)) / 2e-4
    t0 = max(2.5fwhm, 60.0); tg = t0 + ng(lp) * (N - 2np) * h; Tend = tg + 3fwhm + 20; iw = i0 + m + 60; J = zeros(ComplexF64, ns, ns); sg = fwhm / (2sqrt(log(2)))
    Threads.@threads :dynamic for k in 1:2ns
        a = mod1(k, ns); on = k <= ns; st = MetaFD.NLMaxwell1D(N, h, mats, dom; npml = np); c = zeros(ComplexF64, ns)
        while st.t < Tend
            t = st.t + st.dt / 2; r = t < 30 ? sinpi(t / 60)^2 : 1.0; MetaFD.step!(st; src = (np + 40, 2n(lp) / h * ((on ? x * exp(-(t - t0)^2 / (2sg^2)) * sin(2π / lp * (t - t0)) : 0.0) + r * seed * x * sin(2π * fs[a] * t))))
            if st.t > tg - 3.5fwhm - 20; u = st.E[iw] * st.dt * min(1.0, sqrt(max(0.0, sinpi((st.t - (tg - 3.5fwhm - 20)) / (Tend - (tg - 3.5fwhm - 20)))))); for j in 1:ns; c[j] += u * cis(2π * fi[j] * st.t); end; end
        end
        lock(JSA_LOCK) do; J[a, :] .+= (on ? 1 : -1) .* c ./ sqrt.(fi); end
    end
    (J = J, fs = fs, fi = fi, period = per, bandwidth = bw)
end
const JSA_LOCK = ReentrantLock()
