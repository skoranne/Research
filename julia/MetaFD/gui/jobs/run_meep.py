"""Runner for solver `meep`: MEEP 1.36 (2D FDTD) linear R / T spectra and a CW SHG run with MEEP's scalar chi2.

    python3 gui/jobs/run_meep.py job.json result.json      (re-execs into ~/miniconda3/envs/pymeep if meep is missing)

Mapping: lab x (periodic) -> MEEP x, lab z (depth, +z into the substrate) -> MEEP -y, lab y (invariant) -> MEEP z.
A y-polarised FF (lab) is MEEP's Ez (TE, out of plane); x-pol is Hz-polarised (Ex/Ey in plane).
Materials: each axis of every dispersive material (LiNbO3 Zelmon, SiO2 Malitson) is one Lorentz pole + eps_inf fitted
EXACTLY at omega and 2 omega (pole wavelength chosen per medium, 0.18 um upward, so that eps_inf >= 1), so both the FF and the SH see the right index; loss_Q is a
D-conductivity giving Im eps = Re eps / Q at the FF.  chi2: MEEP's E_chi2 is a scalar applied per component
(P_i = chi2 E_i^2).  With E along the LN c-axis (y-pol, X-cut) only the d33 channel is excited, and E_chi2 = 2 d33 is exact;
for other polarisations this is the "diagonal chi2 approximation" (labelled in the result).
Steps: (1) empty + structure broadband runs -> R(λ), T(λ) (flux spectra, reflected flux by load_minus_flux_data);
(2) resonance from the spectrum (patterned) -> CW SHG at MEEP's own resonance (or λ0), demodulated FF / SH line fields
above and below the structure, plane-wave order decomposition -> η/I top / bottom; an empty CW run gives |E_inc|.
params: resolution, lambda_min, lambda_max, points, shg, linear, periods_cw, shg_at (resonance | lambda0)
"""
import os, sys, math, cmath
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
from solver_common import *  # noqa: E402,F401,F403

reexec_with("meep", ["~/miniconda3/envs/pymeep/bin/python"])
import numpy as np  # noqa: E402
import meep as mp  # noqa: E402

EU = 1e9          # field unit: 1 MEEP field unit = 1 V/nm


def fit_pole(e1, e2, f1, f2, f0):
    L1 = f0 ** 2 / (f0 ** 2 - f1 ** 2); L2 = f0 ** 2 / (f0 ** 2 - f2 ** 2)
    sig = (e2 - e1) / (L2 - L1)
    return e1 - sig * L1, sig


def body(job, R):
    s = job["structure"]
    m = model(s)
    R["notes"] += m["notes"]
    if m["dim"] != 1 or m["ptype"] not in ("none", "grating", "dimer_grating"):
        raise ValueError("meep runner: 1D gratings and unpatterned stacks only (2D simulation); got %s" % m["ptype"])
    if abs(m["theta"]) > 1e-9:
        warn(R, "normal incidence only: theta ignored")
    if m["side"] == "bottom":
        raise ValueError("meep runner: incidence from the superstrate only")
    res = param(job, "resolution", 60)
    lam0 = m["lam"]; f1 = 1 / lam0; f2 = 2 * f1
    Lx = m["Lx"] if m["patterned"] else 1.0 / res * 4        # unpatterned: a few pixels wide periodic strip
    ypol = m["pol"] in ("y", "p")
    comp = mp.Ez if ypol else mp.Hz
    Q = s.get("loss_Q")
    Q = float(Q) if isinstance(Q, (int, float)) and Q > 0 else None
    f0 = 1 / 0.18
    cache = {}

    def medium(epsf, nl):
        key = (id(epsf), nl)
        if key in cache:
            return cache[key]
        e1 = epsf(lam0); e2 = epsf(lam0 / 2)
        # lab (x, y, z) -> meep (x, z, y):  meep eps_diag = (e_lab_x, e_lab_z, e_lab_y)
        perm = (0, 2, 1)
        # pole wavelength: the deepest UV one (from 0.18 um up to 0.8 lam0/2) that keeps eps_inf >= 1 on every axis;
        # eps_inf < 1 (LN x/z with a 0.18 um pole: eps_inf = -0.08) is unstable in MEEP
        best = None
        for k in range(60):
            lp = 0.18 + k * (0.4 * lam0 - 0.18) / 59
            fit = [fit_pole(e1[c].real, e2[c].real, f1, f2, 1 / lp) for c in perm]
            mn = min(a for a, _ in fit)
            if best is None or mn > best[0]:
                best = (mn, lp, fit)
            if mn >= 1.0:
                best = (mn, lp, fit)
                break
        _, lp, fit = best
        fp = 1 / lp
        ei = [a for a, _ in fit]; sg = [b for _, b in fit]
        kw = {}
        if any(abs(x) > 1e-12 for x in sg):
            kw["E_susceptibilities"] = [mp.LorentzianSusceptibility(frequency=fp, gamma=0, sigma_diag=mp.Vector3(*sg))]
            note(R, "medium eps(lam0) = (%s): Lorentz pole at %.3f um, eps_inf = (%s)" % (
                ", ".join("%.4f" % e1[c].real for c in perm), lp, ", ".join("%.4f" % x for x in ei)))
        if Q is not None and abs(e1[0].imag) > 0:
            kw["D_conductivity_diag"] = mp.Vector3(*(2 * math.pi * f1 / Q,) * 3)
        if nl:
            chi = chi2_lab(s)
            ax = 1 if ypol else 0
            kw["E_chi2"] = chi[ax][ax][ax] * 1e-12 * EU          # chi = 2 d (m/V) x field unit
        if min(ei) < 1:
            warn(R, "fitted eps_inf < 1 for a material (%.3f); MEEP may need a smaller Courant number" % min(ei))
        med = mp.Medium(epsilon_diag=mp.Vector3(*ei), **kw)
        cache[key] = med
        return med

    layers = m["layers"]
    ttot = sum(L["d"] for L in layers)
    dpml = 1.0
    y_src = 1.4; y_top = 0.7; y_bot = -ttot - 1.0
    ymax = y_src + 0.4; ymin = y_bot - 0.5
    sy = (ymax - ymin) + 2 * dpml
    yc = (ymax + ymin) / 2                     # cell centre in "structure" coordinates (top surface at y = 0)
    cell = mp.Vector3(Lx, sy, 0)
    to_m = lambda y: y - yc                    # structure y -> meep y

    def geometry(empty):
        g = []
        if empty:
            return g
        sub = medium(m["sub"], False)
        g.append(mp.Block(center=mp.Vector3(0, to_m((-ttot + ymin - dpml) / 2)), size=mp.Vector3(mp.inf, (-ttot) - (ymin - dpml)), material=sub))
        z = 0.0
        for L in layers:
            yt, yb = -z, -z - L["d"]
            if L["rects"]:
                g.append(mp.Block(center=mp.Vector3(0, to_m((yt + yb) / 2)), size=mp.Vector3(mp.inf, L["d"]), material=medium(L["bg"], False)))
                for (x1, x2, _, _, fe, nl) in L["rects"]:
                    g.append(mp.Block(center=mp.Vector3((x1 + x2) / 2 - Lx / 2, to_m((yt + yb) / 2)), size=mp.Vector3(x2 - x1, L["d"]),
                                      material=medium(fe, nl)))
            else:
                g.append(mp.Block(center=mp.Vector3(0, to_m((yt + yb) / 2)), size=mp.Vector3(mp.inf, L["d"]), material=medium(L["bg"], L["nl"])))
            z += L["d"]
        return g

    sup_med = medium(m["sup"], False)
    pml = [mp.PML(dpml, direction=mp.Y)]
    lams = lambda_grid(job, lam0, m["patterned"])
    met = R["metrics"]
    lam_shg = lam0
    q_est = [None]

    if param(job, "linear", True):
        fmin, fmax = 1 / max(lams), 1 / min(lams)
        fc = (fmin + fmax) / 2; df = max(3 * (fmax - fmin), 0.1 * fc)
        freqs = [1 / l for l in lams]
        src = [mp.Source(mp.GaussianSource(fc, fwidth=df), component=comp, center=mp.Vector3(0, to_m(y_src)), size=mp.Vector3(Lx, 0))]
        Tmax = float(param(job, "T_max", 4000.0))

        def flux_run(empty, minus=None):
            sim = mp.Simulation(cell_size=cell, resolution=res, boundary_layers=pml, sources=src, geometry=geometry(empty),
                                default_material=sup_med, k_point=mp.Vector3(), dimensions=2)
            ft = sim.add_flux(freqs, mp.FluxRegion(center=mp.Vector3(0, to_m(y_top)), size=mp.Vector3(Lx, 0)))
            fb = sim.add_flux(freqs, mp.FluxRegion(center=mp.Vector3(0, to_m(y_bot)), size=mp.Vector3(Lx, 0)))
            if minus is not None:
                sim.load_minus_flux_data(ft, minus)
            pt = mp.Vector3(0, to_m(y_bot))
            dec = mp.stop_when_fields_decayed(50, comp, pt, 1e-7)
            sim.run(until_after_sources=lambda sim_: dec(sim_) or sim_.meep_time() > Tmax)
            if sim.meep_time() > Tmax:
                warn(R, "linear run reached %.0f time units" % sim.meep_time())
            out = (np.array(mp.get_fluxes(ft)), np.array(mp.get_fluxes(fb)), sim.get_flux_data(ft), sim.meep_time())
            return out
        progress("meep linear: empty run (res %d, cell %.3f x %.3f um)" % (res, Lx, sy))
        inc_t, inc_b, data0, t0 = flux_run(True)
        progress("meep linear: structure run (empty run %.0f time units)" % t0)
        rt, tb, _, t1 = flux_run(False, minus=data0)
        Rs = list(-rt / inc_t); Ts = list(tb / inc_t)
        # transmitted flux normalised by the incident flux in the superstrate (same plane wave, same Lx)
        progress("structure run: %.0f time units" % t1)
        R["spectra"] = {"x": lams, "xlabel": "λ (µm)", "series": {"R": Rs, "T": Ts, "A": [1 - a - b for a, b in zip(Rs, Ts)]}}
        k0 = min(range(len(lams)), key=lambda k: abs(lams[k] - lam0))
        met["R"] = Rs[k0]; met["T"] = Ts[k0]; met["A"] = 1 - Rs[k0] - Ts[k0]
        if abs(lams[k0] - lam0) > 1e-9:
            note(R, "metrics R/T at the nearest spectral point λ = %.5f um" % lams[k0])
        if m["patterned"] and len(lams) > 4:
            base = (Rs[0] + Rs[-1]) / 2
            i = max(range(len(Rs)), key=lambda k: abs(Rs[k] - base))
            if 0 < i < len(lams) - 1:
                # parabolic refinement of the extremum
                y0, y1, y2 = Rs[i - 1], Rs[i], Rs[i + 1]; den = y0 - 2 * y1 + y2
                dl = 0.5 * (y0 - y2) / den if den != 0 else 0
                lam_res = lams[i] + dl * (lams[i + 1] - lams[i])
                met["lambda_res_um"] = lam_res
                dev2 = [abs(r - base) for r in Rs]
                fw = fwhm_interp(lams, dev2)
                if math.isfinite(fw) and fw > 0:
                    met["Q"] = lam_res / fw
                    q_est[0] = lam_res / fw
                if str(param(job, "shg_at", "resonance")) == "resonance":
                    lam_shg = lam_res

    has_nl = any(L["nl"] or any(r[5] for r in L["rects"]) for L in layers)
    if param(job, "shg", True) and has_nl:
        if not ypol:
            warn(R, "SHG with x-pol FF uses MEEP's scalar chi2 on both in-plane components: diagonal-chi2 approximation (d22 only)")
        f = 1 / lam_shg
        # field amplitudes: CW soft source; settle time from the resonance Q (loaded) if available
        nper = param(job, "periods_cw", 0)
        if nper <= 0:
            if m["patterned"]:
                qq = q_est[0] if q_est[0] else 1500.0
                nper = int(min(max(5 * qq / math.pi, 100), 4000))
            else:
                nper = 60
        T_end = nper / f
        amp = 1e-3
        nx = max(int(round(Lx * res)), 1)
        dt_s = 1 / (f * 24)
        nrec = 30

        # MEEP's CW turn-on is (1 + tanh(t / width - 3)) / 2: width = 2 periods -> on after ~10 periods
        def cw_run(empty):
            srcs = [mp.Source(mp.ContinuousSource(frequency=f, width=2 / f), component=comp, amplitude=amp,
                              center=mp.Vector3(0, to_m(y_src)), size=mp.Vector3(Lx, 0))]
            sim = mp.Simulation(cell_size=cell, resolution=res, boundary_layers=pml, sources=srcs, geometry=geometry(empty),
                                default_material=sup_med, k_point=mp.Vector3(), dimensions=2)
            rec = {"t": [], "top": [], "bot": []}

            def grab(sim_):
                rec["t"].append(sim_.meep_time())
                rec["top"].append(np.array(sim_.get_array(component=comp, center=mp.Vector3(0, to_m(y_top)), size=mp.Vector3(Lx, 0))).ravel())
                rec["bot"].append(np.array(sim_.get_array(component=comp, center=mp.Vector3(0, to_m(y_bot)), size=mp.Vector3(Lx, 0))).ravel())
            sim.run(until=T_end - nrec / f)
            sim.run(mp.at_every(dt_s, grab), until=nrec / f)
            return rec

        def demod_lines(rec, fr):
            ts = np.array(rec["t"])
            cols = [np.cos(2 * np.pi * q * ts) for q in fr] + [np.sin(2 * np.pi * q * ts) for q in fr] + [np.ones_like(ts)]
            A = np.stack(cols, 1)
            outd = {}
            for key in ("top", "bot"):
                X = np.stack(rec[key], 0)
                C, *_ = np.linalg.lstsq(A, X, rcond=None)
                outd[key] = [C[k] + 1j * C[len(fr) + k] for k in range(len(fr))]
            return outd

        progress("meep SHG: empty CW run at λ = %.5f um (%d periods)" % (lam_shg, nper))
        T_full = T_end
        T_end = min(T_full, 60 / f)
        e0 = demod_lines(cw_run(True), [f, 2 * f])
        T_end = T_full
        Einc = float(np.mean(np.abs(e0["top"][0])))
        progress("incident |E| = %.4e (V/nm); structure CW run, %d periods" % (Einc, nper))
        e1 = demod_lines(cw_run(False), [f, 2 * f])
        n_in = cmath.sqrt(m["sup"](lam_shg)[1]).real

        def order_power(a, n_med, lam_h):
            N = len(a); out = 0.0
            for mm in range(-5, 6):
                sth = mm * lam_h / (Lx * n_med)
                if abs(sth) >= 1 or (not m["patterned"] and mm != 0):
                    continue
                Am = np.mean(a * np.exp(-2j * np.pi * mm * (np.arange(N) + 0.5) / N))
                out += n_med * abs(Am) ** 2 * math.sqrt(1 - sth ** 2)
            return out
        lh = lam_shg / 2
        ax = 1 if ypol else 0
        n_top = cmath.sqrt(m["sup"](lh)[ax]).real; n_bot = cmath.sqrt(m["sub"](lh)[ax]).real
        den = 0.5 * CEPS * n_in ** 2 * (Einc * EU) ** 4
        et = order_power(e1["top"][1] * EU, n_top, lh) / den * 1e4
        eb = order_power(e1["bot"][1] * EU, n_bot, lh) / den * 1e4
        # FF R / T at the SHG wavelength from the CW lines (order 0 + diffraction)
        Rff = order_power((e1["top"][0] - e0["top"][0]), n_in, lam_shg) / (n_in * Einc ** 2)
        Tff = order_power(e1["bot"][0], cmath.sqrt(m["sub"](lam_shg)[ax]).real, lam_shg) / (n_in * Einc ** 2)
        met["eta_shg_cm2_W"] = et + eb; met["eta_shg_top_cm2_W"] = et; met["eta_shg_bottom_cm2_W"] = eb
        met["R_cw"] = Rff; met["T_cw"] = Tff; met["lambda_shg_um"] = lam_shg
        if "R" not in met:
            met["R"] = Rff; met["T"] = Tff; met["A"] = 1 - Rff - Tff
        progress("η/I = %.4e cm²/W (top %.3e bottom %.3e) at λ = %.5f; CW R = %.4f T = %.4f" % (et + eb, et, eb, lam_shg, Rff, Tff))
        note(R, ("chi2: MEEP scalar E_chi2 = χ_yyy = 2 d33 on Ez (lab y = LN c-axis): exact for the d33 channel of y-pol X-cut"
                 if ypol else "chi2: diagonal-chi2 approximation (MEEP scalar chi2 applied per component)"))
        note(R, "SHG run at λ = %.5f um (%s), %d FF periods, %d-period demodulation window" %
             (lam_shg, "MEEP resonance" if abs(lam_shg - lam0) > 1e-9 else "λ0", nper, nrec))
    note(R, "MEEP %s 2D, resolution %d px/um, materials: one Lorentz pole per axis fitted exactly at ω and 2ω%s" %
         (mp.__version__, res, ", loss_Q as D-conductivity" if Q else ""))


run_job(body)
