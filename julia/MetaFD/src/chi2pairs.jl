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
