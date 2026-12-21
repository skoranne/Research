#!/usr/bin/env python3
"""g4params.py -- G4CMP phonon constants from MLIP force constants with phono3py.

  isotope   OUTDIR --mesh N N N           Tamura isotope constant A (rate = A nu^4, nu in Hz) from phono3py's mode-resolved
                                          isotope scattering (natural abundances), fitted on acoustic modes at low nu.
  decay     OUTDIR --mesh N N N --dirs .. Anharmonic spontaneous decay of the LA phonon at T = 0: rate = B nu^5 fitted to
                                          phono3py imaginary self-energies of LA modes at small q, and the L -> TT fraction
                                          (G4CMP decayTT) from the final-state-resolved (detailed) gammas.

Conventions (G4CMP G4CMPPhononScatteringRate / G4CMPDownconversionRate): rate = A (E/h)^4, rate = B (E/h)^5, E/h in Hz.
phono3py Gamma is the half width in THz (ordinary frequency): 1/tau = 2 * (2 pi Gamma) = 4 pi Gamma * 1e12  [s^-1].
Writes OUTDIR/g4_isotope.json, OUTDIR/g4_decay.json and appends to OUTDIR/log.txt.
"""
import argparse
import json
import os
import time

import numpy as np

import ph3tools as T


def rate_from_gamma(g_THz):
    return 4 * np.pi * np.asarray(g_THz) * 1e12


def isotope(outdir, mesh, nac=None, fmax_fit=None):
    ph3 = T.load(outdir, nac, mesh)
    ph3.init_phph_interaction()
    t0 = time.time()
    ph3.run_thermal_conductivity(temperatures=[300.0], is_isotope=True, write_kappa=False)
    tc = ph3.thermal_conductivity
    f = np.asarray(tc.frequencies)            # (gp, band)
    giso = np.asarray(tc.gamma_isotope)[0]   # (gp, band) for sigma 0
    w = np.asarray(tc.grid_weights)
    nb = f.shape[1]
    fac = np.max(f[:, :3])
    fmax_fit = fmax_fit or 0.35 * fac
    sel = (f[:, :3] > 0.05) & (f[:, :3] < fmax_fit) & (giso[:, :3] > 0)
    nu = f[:, :3][sel] * 1e12
    r = rate_from_gamma(giso[:, :3][sel])
    ww = np.repeat(w[:, None], 3, axis=1)[sel]
    # weighted fit of r = A nu^4 (least squares in log, and direct ratio median)
    A_log = np.exp(np.sum(ww * (np.log(r) - 4 * np.log(nu))) / np.sum(ww))
    p = np.polyfit(np.log(nu), np.log(r), 1, w=np.sqrt(ww))
    # per-mode (ST, FT, L) constants
    per = []
    for b in range(3):
        s = (f[:, b] > 0.05) & (f[:, b] < fmax_fit) & (giso[:, b] > 0)
        per.append(float(np.exp(np.median(np.log(rate_from_gamma(giso[s, b])) - 4 * np.log(f[s, b] * 1e12)))))
    mv = getattr(ph3, "mass_variances", None)
    res = dict(mesh=list(mesh), A_s3=float(A_log), slope=float(p[0]), A_per_mode=per, fmax_fit_THz=float(fmax_fit),
               acoustic_max_THz=float(fac), n_modes=int(sel.sum()), t=time.time() - t0,
               mass_variances=None if mv is None else np.asarray(mv).tolist(),
               nu_THz=(nu / 1e12).tolist()[:4000], rate=r.tolist()[:4000])
    json.dump(res, open(os.path.join(outdir, "g4_isotope.json"), "w"))
    T.log(outdir, f"# isotope (natural abundance) mesh {mesh}: A = {A_log:.4g} s^3 (log-fit slope {p[0]:.3f}, ideal 4), per mode "
                  f"ST/FT/L = {per[0]:.3g}/{per[1]:.3g}/{per[2]:.3g}; fit nu < {fmax_fit:.2f} THz, {sel.sum()} modes, {time.time() - t0:.0f} s")
    return res


def q_addresses(mesh, dirs, nmax):
    out = []
    for d in dirs:
        d = np.array(d, dtype=int)
        for n in range(1, nmax + 1):
            out.append((tuple(d), n, tuple(n * d)))
    return out


def decay(outdir, mesh, dirs, nmax, nac=None, la_band=2, workers=None):
    ph3 = T.load(outdir, nac, mesh)
    ph3.band_indices = [[la_band]]
    ph3.init_phph_interaction()
    grid = ph3.grid
    addr = np.asarray(grid.addresses)
    rows = []
    t0 = time.time()
    for d, n, a in q_addresses(mesh, dirs, nmax):
        hit = np.where(np.all(addr == np.array(a), axis=1))[0]
        if len(hit) == 0:
            T.log(outdir, f"  decay: address {a} not on the BZ grid"); continue
        gp = int(hit[0])
        t1 = time.time()
        v = ph3.run_imag_self_energy([gp], temperatures=[0.0], frequency_points_at_bands=True, keep_gamma_detail=True)
        g = np.asarray(v.gammas).ravel()
        freqs = ph3.phph_interaction.get_phonons()[0][gp]
        nu = float(freqs[la_band])
        gam = float(g[0])
        frac_TT = np.nan
        if v.detailed_gammas is not None and len(v.detailed_gammas) > 0:
            dg = np.asarray(v.detailed_gammas[0])      # shape (sigma?, temps, triplets, band0, band, band) or similar
            wt = np.asarray(ph3.phph_interaction.get_triplets_at_q()[1], dtype=float)   # triplet weights
            dg = dg.reshape(-1, dg.shape[-4], dg.shape[-3], dg.shape[-2], dg.shape[-1]).sum(axis=0)  # (triplet, b0, b1, b2)
            dg = np.einsum("t,tbij->ij", wt[: dg.shape[0]], dg)                               # weighted final-pair map
            tot = dg.sum()
            T.log(outdir, f"    (detail check: sum detailed / gamma = {tot / gam if gam else float('nan'):.4f})")
            frac_TT = float(dg[:2, :2].sum() / tot) if tot > 0 else np.nan
            frac_LT = float((dg[2, :2].sum() + dg[:2, 2].sum()) / tot) if tot > 0 else np.nan
            frac_opt = float(1 - (dg[:3, :3].sum() / tot)) if tot > 0 else np.nan
        else:
            frac_LT = frac_opt = np.nan
        rows.append(dict(dir=[int(x) for x in d], n=int(n), gp=gp, nu_THz=nu, gamma_THz=gam, rate=float(rate_from_gamma(gam)),
                         frac_TT=frac_TT, frac_LT=frac_LT, frac_opt=frac_opt, t=time.time() - t1))
        T.log(outdir, f"  decay {d} n={n}: nu_LA={nu:.4f} THz Gamma={gam:.4e} THz rate={rate_from_gamma(gam):.4e} /s "
                      f"B_loc={rate_from_gamma(gam) / (nu * 1e12) ** 5:.4g} s^4 TT={frac_TT:.3f} LT={frac_LT:.3f} opt={frac_opt:.3f} ({time.time() - t1:.0f} s)")
        json.dump(dict(mesh=list(mesh), rows=rows), open(os.path.join(outdir, "g4_decay.json"), "w"), indent=1)
    ok = [r for r in rows if r["rate"] > 0 and np.isfinite(r["rate"])]
    nu = np.array([r["nu_THz"] for r in ok]) * 1e12
    rt = np.array([r["rate"] for r in ok])
    B = float(np.exp(np.median(np.log(rt) - 5 * np.log(nu)))) if len(ok) else np.nan
    p = np.polyfit(np.log(nu), np.log(rt), 1) if len(ok) > 2 else [np.nan, np.nan]
    TT = float(np.nanmean([r["frac_TT"] for r in ok])) if ok else np.nan
    json.dump(dict(mesh=list(mesh), rows=rows, B_s4=B, slope=float(p[0]), decayTT=TT, t=time.time() - t0),
              open(os.path.join(outdir, "g4_decay.json"), "w"), indent=1)
    T.log(outdir, f"# decay (T = 0, LA) mesh {mesh}: B = {B:.4g} s^4 (median of rate/nu^5; log-log slope {p[0]:.2f}, ideal 5), "
                  f"decayTT = {TT:.3f}, {time.time() - t0:.0f} s")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("cmd"); p.add_argument("outdir")
    p.add_argument("--mesh", type=int, nargs=3, required=True)
    p.add_argument("--dirs", default="100,110,111")
    p.add_argument("--nmax", type=int, default=6)
    p.add_argument("--nac", default=None)
    p.add_argument("--la", type=int, default=2)
    p.add_argument("--fmax", type=float, default=None)
    p.add_argument("--force", action="store_true")
    o = p.parse_args()
    done = os.path.join(o.outdir, "g4_isotope.json" if o.cmd == "isotope" else "g4_decay.json")
    if not o.force and os.path.exists(done) and (o.cmd == "isotope" or "B_s4" in json.load(open(done))):
        print(f"{done} exists, skipping (use --force)"); return
    if o.cmd == "isotope":
        isotope(o.outdir, o.mesh, o.nac, o.fmax)
    elif o.cmd == "decay":
        dirs = [[int(c) if c != "m" else -1 for c in s] for s in o.dirs.split(",")]
        decay(o.outdir, o.mesh, dirs, o.nmax, o.nac, o.la)


if __name__ == "__main__":
    main()
