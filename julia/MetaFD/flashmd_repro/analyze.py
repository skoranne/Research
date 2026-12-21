"""Analysis of the FlashMD water runs: RDFs (O-O, O-H, H-H), O MSD + diffusion coefficient,
per-species kinetic temperatures (equipartition), molecular COM VACF, all/per-species VDOS,
throughput from timing.csv, energy drift from sim.pot.

Usage: python analyze.py OUTDIR RUNDIR:label[:skip_ps] [...]
Writes OUTDIR/<label>.npz (curves) and OUTDIR/<label>.json (scalars)."""
import sys, os, glob, json
import numpy as np

KB = 8.617333262e-5  # eV/K
AMU_A2_FS2_TO_EV = 103.6427  # 1 amu A^2/fs^2 = 103.64 eV
MASS = {"O": 15.999, "H": 1.008}


def load(rundir, skip_ps=0.0):
    fs = sorted(glob.glob(os.path.join(rundir, "traj_*.npz")))
    if not fs:
        raise FileNotFoundError(rundir)
    d0 = np.load(fs[0])
    q = np.concatenate([np.load(f)["q"] for f in fs])
    v = np.concatenate([np.load(f)["v"] for f in fs])
    step = np.concatenate([np.load(f)["step"] for f in fs])
    tau = float(d0["tau_fs"])
    names = [str(x) for x in d0["names"]]
    L = float(np.asarray(d0["cell"])[0])
    # drop duplicates from restarts (keep last occurrence order)
    _, idx = np.unique(step, return_index=True)
    q, v, step = q[idx], v[idx], step[idx]
    t = step * tau / 1000.0  # ps
    keep = t >= t[0] + skip_ps
    return dict(q=q[keep], v=v[keep], t=t[keep], tau=tau, names=np.array(names), L=L,
                dt_frame=float(np.median(np.diff(t))) if len(t) > 1 else tau / 1000)


def rdf(q, names, L, nframes=2000, rmax=None, dr=0.02):
    rmax = rmax or L / 2
    sel = np.linspace(0, len(q) - 1, min(nframes, len(q))).astype(int)
    O = names == "O"; H = names == "H"
    nO, nH = O.sum(), H.sum()
    edges = np.arange(0, rmax + dr, dr)
    hist = {k: np.zeros(len(edges) - 1) for k in ["OO", "OH", "HH"]}
    for i in sel:
        x = q[i].astype(np.float64)
        for k, A, B in [("OO", O, O), ("OH", O, H), ("HH", H, H)]:
            d = x[A][:, None, :] - x[B][None, :, :]
            d -= L * np.round(d / L)
            r = np.sqrt((d ** 2).sum(-1))
            if A is B:
                r = r[np.triu_indices(len(r), 1)]
            hist[k] += np.histogram(r.ravel(), edges)[0]
    rc = 0.5 * (edges[1:] + edges[:-1])
    shell = 4 / 3 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    V = L ** 3
    out = {"r": rc}
    for k, na, nb, same in [("OO", nO, nO, True), ("OH", nO, nH, False), ("HH", nH, nH, True)]:
        npairs = na * (na - 1) / 2 if same else na * nb
        out[k] = hist[k] / len(sel) / (npairs / V * shell)
    return out


def msd_fft(x):
    """x: (T, N, 3) unwrapped -> MSD(lag) averaged over atoms and time origins."""
    T = x.shape[0]
    n = 2 * T
    F = np.fft.rfft(x, n=n, axis=0)
    S2 = np.fft.irfft(F * F.conj(), n=n, axis=0)[:T].sum(-1)  # (T,N)
    S2 /= (T - np.arange(T))[:, None]
    D = (x ** 2).sum(-1)  # (T,N)
    D = np.vstack([D, np.zeros((1, D.shape[1]))])
    Q = 2 * D.sum(0)
    S1 = np.zeros((T, D.shape[1]))
    for m in range(T):
        Q = Q - D[m - 1] - D[T - m]
        S1[m] = Q / (T - m)
    return (S1 - 2 * S2).mean(1)


def unwrap(q, L):
    dq = np.diff(q, axis=0)
    dq -= L * np.round(dq / L)
    return np.concatenate([q[:1], q[:1] + np.cumsum(dq, axis=0)])


def acf(v, maxlag):
    """v: (T, N, 3) -> <v(0).v(t)> averaged over atoms, origins (FFT)."""
    T = v.shape[0]
    n = 1 << int(np.ceil(np.log2(2 * T)))
    F = np.fft.rfft(v, n=n, axis=0)
    c = np.fft.irfft((F * F.conj()).real, n=n, axis=0)[:maxlag].sum(-1).mean(1)
    return c / (T - np.arange(maxlag))


def vdos(v, dt_ps, maxlag_ps=2.0):
    """Mass-unweighted VDOS from the velocity ACF (Hann window), frequency in cm^-1."""
    nl = min(int(maxlag_ps / dt_ps), v.shape[0] // 2)
    c = acf(v, nl)
    w = np.hanning(2 * nl)[nl:]
    cw = np.concatenate([c * w, (c * w)[1:][::-1]])
    spec = np.fft.rfft(cw).real * dt_ps
    f_THz = np.fft.rfftfreq(len(cw), dt_ps)
    return f_THz * 33.35641, spec / max(spec.max(), 1e-30), c


def analyze(rundir, label, skip_ps=0.0):
    d = load(rundir, skip_ps)
    q, v, t, names, L = d["q"], d["v"], d["t"], d["names"], d["L"]
    res = {"label": label, "rundir": rundir, "tau_fs": d["tau"], "frames": int(len(t)),
           "t0_ps": float(t[0]), "t1_ps": float(t[-1]), "sim_ps": float(t[-1] - t[0]),
           "frame_dt_fs": d["dt_frame"] * 1000}
    curves = {}
    # temperatures per species
    for sp in ["O", "H"]:
        sel = names == sp
        ke = 0.5 * MASS[sp] * (v[:, sel] ** 2).sum(-1) * AMU_A2_FS2_TO_EV  # (T, n)
        Ts = ke.mean(1) * 2 / (3 * KB)
        curves[f"T_{sp}"] = Ts
        res[f"T_{sp}_K"] = float(Ts.mean())
        res[f"T_{sp}_std_K"] = float(Ts.std())
    m = np.array([MASS[s] for s in names])
    ke_tot = 0.5 * (m[None, :, None] * v ** 2).sum((1, 2)) * AMU_A2_FS2_TO_EV
    Tt = ke_tot * 2 / ((3 * len(m) - 3) * KB)
    curves["T_all"] = Tt; curves["t"] = t
    res["T_all_K"] = float(Tt.mean())
    nhalf = len(Tt) // 2
    res["T_first_half_K"] = float(Tt[:nhalf].mean()); res["T_second_half_K"] = float(Tt[nhalf:].mean())
    # RDF
    g = rdf(q, names, L)
    curves.update({f"g{k}": g[k] for k in ["OO", "OH", "HH"]}); curves["r"] = g["r"]
    r = g["r"]
    for k, lo, hi, nm in [("OO", 2.4, 3.2, "peak1"), ("OO", 3.0, 3.8, "min1"), ("OO", 4.0, 5.0, "peak2"),
                          ("OH", 1.5, 2.2, "peak_hb"), ("OH", 2.2, 2.8, "min_hb"),
                          ("HH", 2.0, 2.8, "peak_inter"), ("OH", 0.8, 1.2, "peak_intra")]:
        s = (r >= lo) & (r <= hi)
        gg = g[k][s]
        i = gg.argmin() if nm.startswith("min") else gg.argmax()
        res[f"g{k}_{nm}"] = float(gg[i]); res[f"r{k}_{nm}"] = float(r[s][i])
    # MSD of O, diffusion
    O = names == "O"
    stride = max(1, int(round(0.016 / d["dt_frame"])))  # ~16 fs resolution is plenty
    xo = unwrap(q[::stride, O].astype(np.float64), L)
    dtm = d["dt_frame"] * stride
    T = len(xo)
    msd = msd_fft(xo)
    lag = np.arange(T) * dtm
    curves["msd_t"] = lag[: T // 2]; curves["msd"] = msd[: T // 2]
    lo, hi = 2.0, min(10.0, lag[-1] / 4)
    s = (lag >= lo) & (lag <= hi)
    if s.sum() > 3:
        D = np.polyfit(lag[s], msd[s], 1)[0] / 6.0  # A^2/ps
        res["D_O_1e-5cm2s"] = float(D * 10.0); res["D_fit_window_ps"] = [lo, float(hi)]
        # block estimate: 4 independent blocks
        Ds = []
        nb = 4
        for b in range(nb):
            xb = xo[b * T // nb:(b + 1) * T // nb]
            mb = msd_fft(xb); lb = np.arange(len(xb)) * dtm
            hib = min(hi, lb[-1] / 3)
            sb = (lb >= min(lo, hib / 2)) & (lb <= hib)
            if sb.sum() > 3:
                Ds.append(np.polyfit(lb[sb], mb[sb], 1)[0] / 6 * 10)
        if len(Ds) > 1:
            res["D_O_block_mean"] = float(np.mean(Ds)); res["D_O_block_sem"] = float(np.std(Ds, ddof=1) / np.sqrt(len(Ds)))
    # COM VACF (molecules O,H,H in order)
    nmol = O.sum()
    iO = np.where(O)[0]
    if np.all(names[iO + 1] == "H") and np.all(names[iO + 2] == "H"):
        vc = (MASS["O"] * v[:, iO] + MASS["H"] * (v[:, iO + 1] + v[:, iO + 2])) / (MASS["O"] + 2 * MASS["H"])
        nl = min(int(2.0 / d["dt_frame"]) + 1, len(vc) // 2)
        c = acf(vc.astype(np.float64), nl)
        curves["vacf_t"] = np.arange(nl) * d["dt_frame"]; curves["vacf_com"] = c / c[0]
        # Green-Kubo, integrated to 2 ps: v in A/fs -> c*1e6 A^2/ps^2
        res["D_GK_com_2ps_1e-5cm2s"] = float(np.trapezoid(c, dx=d["dt_frame"]) * 1e6 / 3 * 10)
    # VDOS
    for sp, sel in [("all", np.ones(len(names), bool)), ("O", O), ("H", names == "H")]:
        f, sp_, _ = vdos(v[:, sel].astype(np.float64), d["dt_frame"])
        curves[f"vdos_{sp}"] = sp_; curves["vdos_f"] = f
    f = curves["vdos_f"]; sH = curves["vdos_H"]
    for nm, lo, hi in [("bend", 1400, 1900), ("stretch", 2800, 4200), ("libr", 300, 1200)]:
        s = (f >= lo) & (f <= hi)
        if s.sum() > 2:
            res[f"vdos_H_{nm}_peak_cm"] = float(f[s][sH[s].argmax()])
    res["nyquist_cm"] = float(f[-1])
    # throughput
    tf = os.path.join(rundir, "timing.csv")
    if os.path.exists(tf):
        tm = np.genfromtxt(tf, delimiter=",", names=True)
        tm = np.atleast_1d(tm)
        steady = tm[(tm["nsteps"] > 0) & (tm["first"] == 0)]  # drop warm-up block of every job
        wall = steady["wall_s"].sum(); simps = steady["sim_ps"].sum()
        res["ns_per_day"] = float(simps * 1e-3 / (wall / 86400)); res["timing_wall_s"] = float(wall)
        res["timing_sim_ps"] = float(simps)
    # energy drift (conserved quantity), if available
    pf = os.path.join(rundir, "sim.pot")
    if os.path.exists(pf):
        try:
            P = np.atleast_2d(np.loadtxt(pf))
            P = P[P[:, 1] >= t[0]]
            if len(P) > 3:
                res["conserved_drift_meV_per_atom_per_ps"] = float(np.polyfit(P[:, 1], P[:, 4], 1)[0] * 1000 / len(names))
                res["epot_mean_eV"] = float(P[:, 2].mean())
        except Exception as e:
            res["pot_error"] = str(e)
    return res, curves


if __name__ == "__main__":
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    for spec in sys.argv[2:]:
        parts = spec.split(":")
        rd, lab = parts[0], parts[1]
        skip = float(parts[2]) if len(parts) > 2 else 0.0
        res, curves = analyze(rd, lab, skip)
        np.savez(os.path.join(out, f"{lab}.npz"), **curves)
        json.dump(res, open(os.path.join(out, f"{lab}.json"), "w"), indent=1)
        print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in res.items()}))
