#!/usr/bin/env python3
"""collect.py RESULTROOT -> RESULTROOT/kappa.csv, g4params.csv, harmonic_*.csv, band_*.csv (flat text for Julia)."""
import glob, json, os, sys
import numpy as np
R = sys.argv[1]
rows = []
for f in sorted(glob.glob(os.path.join(R, "*", "kappa_*.json")) + glob.glob(os.path.join(R, "matbench", "*", "kappa_*.json"))):
    d = json.load(open(f)); mat = os.path.relpath(os.path.dirname(f), R).replace("/", "_"); tag = os.path.basename(f)[6:-5]
    K = np.array(d["kappa"]); P = np.array(d.get("kappa_P_RTA", d["kappa"])); C = np.array(d.get("kappa_C", np.zeros_like(K)))
    for i, T in enumerate(d["T"]):
        rows.append([mat, tag, d["tt"], int(bool(d["iso"])), int(bool(d["lbte"])), d.get("boundary_mfp") or 0, "x".join(map(str, d["mesh"])), T,
                     *K[i][:3], P[i][0], P[i][2], C[i][0], C[i][2], d["t_kappa"]])
with open(os.path.join(R, "kappa.csv"), "w") as fo:
    fo.write("mat,tag,tt,iso,lbte,bmfp_um,mesh,T,kxx,kyy,kzz,kPxx,kPzz,kCxx,kCzz,t_s\n")
    for r in rows: fo.write(",".join(str(x) for x in r) + "\n")
with open(os.path.join(R, "g4params.csv"), "w") as fo:
    fo.write("mat,quantity,value\n")
    for m in ("si", "ln_mp0"):
        fi = os.path.join(R, m, "g4_isotope.json"); fd = os.path.join(R, m, "g4_decay.json")
        if os.path.exists(fi):
            d = json.load(open(fi)); fo.write(f"{m},A_s3,{d['A_s3']}\n{m},A_slope,{d['slope']}\n")
            for k, v in zip(("ST", "FT", "L"), d["A_per_mode"]): fo.write(f"{m},A_{k},{v}\n")
            fo.write(f"{m},A_fmax_THz,{d['fmax_fit_THz']}\n{m},acoustic_max_THz,{d['acoustic_max_THz']}\n")
        if os.path.exists(fd):
            d = json.load(open(fd))
            if "B_s4" in d: fo.write(f"{m},B_s4,{d['B_s4']}\n{m},B_slope,{d['slope']}\n{m},decayTT,{d['decayTT']}\n")
            for r in d["rows"]:
                fo.write(f"{m},decay_row,{r['dir']}|{r['n']}|{r['nu_THz']}|{r['rate']}|{r['frac_TT']}|{r['frac_LT']}|{r['frac_opt']}\n".replace(", ", " "))
        fi2 = os.path.join(R, m, "g4_isotope.json")
        if os.path.exists(fi2):
            d = json.load(open(fi2))
            np.savetxt(os.path.join(R, f"iso_rates_{m}.csv"), np.c_[d["nu_THz"], d["rate"]], delimiter=",")
for f in glob.glob(os.path.join(R, "*", "harmonic*.json")):
    d = json.load(open(f)); m = os.path.basename(os.path.dirname(f)); t = os.path.basename(f)[8:-5]
    with open(os.path.join(R, f"harmonic_{m}{t}.csv"), "w") as fo:
        fo.write("# gamma_TO (cm-1, deg, irrep)\n")
        for x in d["gamma_TO"]: fo.write(f"TO,{x[0]},{x[1]},{x[2]}\n")
        for k in ("gamma_nac_c", "gamma_nac_a"):
            if k in d: fo.write(f"{k}," + ",".join(f"{v:.2f}" for v in d[k]) + "\n")
        for k, v in d["sound_velocities"].items(): fo.write(f"v_{k}," + ",".join(f"{x:.1f}" for x in v) + "\n")
        fo.write(f"fmax_THz,{d['fmax_THz']}\nacoustic_max_THz,{d['acoustic_max_THz']}\n")
    b = d["band"]; x0 = 0.0; out = []
    for dist, fr in zip(b["distances"], b["frequencies"]):
        for xx, ff in zip(dist, fr): out.append([xx, *ff])
    np.savetxt(os.path.join(R, f"band_{m}{t}.csv"), np.array(out), delimiter=",")
    np.savetxt(os.path.join(R, f"dos_{m}{t}.csv"), np.c_[d["dos"]["f"], d["dos"]["g"]], delimiter=",")
print("collected", len(rows), "kappa rows")
