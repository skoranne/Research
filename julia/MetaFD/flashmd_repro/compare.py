"""Compare the FlashMD water runs with the PET-MAD-S reference and with arXiv 2612.20905.
Reads ANADIR/<label>.{json,npz} written by analyze.py; writes CSV, PNG and summary.txt to OUT.
Usage: python compare.py ANADIR OUT"""
import sys, os, json, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ana, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
R, C = {}, {}
for f in sorted(glob.glob(os.path.join(ana, "*.json"))):
    lab = os.path.basename(f)[:-5]
    R[lab] = json.load(open(f)); C[lab] = dict(np.load(f[:-5] + ".npz"))
PAPER_TP = {"S": 2.16, "XS": 4.04, "fm2": 4.75, "fm4": 9.34, "fm8": 17.76, "fm16": 36.06, "fm32": 71.40}
order = [l for l in ["S", "fm2", "fm4", "fm8", "fm16", "fm32", "gle_fm4"] if l in R]
nve = [l for l in order if l != "gle_fm4"]
name = {"S": "PET-MAD-S 0.5 fs", "XS": "PET-MAD-XS 0.5 fs", "gle_fm4": "FlashMD 4 fs + GLE (NVT)"}
for t in [2, 4, 8, 16, 32]:
    name[f"fm{t}"] = f"FlashMD {t} fs NVE"
col = {"S": "k", "fm2": "#1f77b4", "fm4": "#ff7f0e", "fm8": "#2ca02c", "fm16": "#d62728",
       "fm32": "#9467bd", "gle_fm4": "#17becf", "XS": "gray"}
L = []
P = L.append

# ---------------- scalar table -----------------------------------------------------
keys = ["tau_fs", "sim_ps", "frames", "ns_per_day", "T_all_K", "T_O_K", "T_H_K", "T_first_half_K",
        "T_second_half_K", "D_O_1e-5cm2s", "D_O_block_mean", "D_O_block_sem", "D_GK_com_2ps_1e-5cm2s",
        "gOO_peak1", "rOO_peak1", "gOO_min1", "rOO_min1", "gOO_peak2", "gOH_peak_hb", "gOH_min_hb",
        "gHH_peak_inter", "vdos_H_libr_peak_cm", "vdos_H_bend_peak_cm", "vdos_H_stretch_peak_cm",
        "nyquist_cm", "conserved_drift_meV_per_atom_per_ps", "epot_mean_eV"]
labs = [l for l in ["S", "XS"] + order[1:] if l in R]
with open(os.path.join(out, "scalars.csv"), "w") as f:
    f.write("label," + ",".join(keys) + "\n")
    for l in labs:
        f.write(l + "," + ",".join(str(R[l].get(k, "")) for k in keys) + "\n")

# ---------------- throughput ---------------------------------------------------------
P("== Throughput on NVIDIA GB10 (aarch64, shared host), 128 H2O = 384 atoms ==")
P("ns/day from the steady-state blocks of the production runs (warm-up block of every job dropped).")
P(f"{'model':<26}{'ours ns/day':>12}{'ours ratio':>12}{'paper ns/day':>14}{'paper ratio':>13}{'ms/step':>10}")
tpS = R["S"]["ns_per_day"] if "S" in R and "ns_per_day" in R["S"] else None
rows = []
for l in ["S", "XS", "fm2", "fm4", "fm8", "fm16", "fm32"]:
    if l not in R or "ns_per_day" not in R[l]:
        continue
    tp = R[l]["ns_per_day"]; tau = R[l]["tau_fs"]
    ms = tau * 1e-6 / tp * 86400 * 1e3
    rat = tp / tpS if tpS else float("nan")
    prat = PAPER_TP[l] / PAPER_TP["S"]
    rows.append((l, tp, rat, PAPER_TP[l], prat, ms))
    P(f"{name.get(l, l):<26}{tp:12.3f}{rat:12.2f}{PAPER_TP[l]:14.2f}{prat:13.2f}{ms:10.1f}")
with open(os.path.join(out, "throughput.csv"), "w") as f:
    f.write("label,ns_per_day,ratio_vs_S,paper_ns_per_day,paper_ratio,ms_per_step\n")
    for r in rows:
        f.write(",".join(str(x) for x in r) + "\n")
if "gle_fm4" in R and "ns_per_day" in R["gle_fm4"]:
    P(f"{'FlashMD 4 fs + GLE':<26}{R['gle_fm4']['ns_per_day']:12.3f}")
P("")

# ---------------- dynamics / structure --------------------------------------------------
P("== Water observables (NVE production unless noted) ==")
P(f"{'run':<26}{'sim ps':>7}{'T K':>7}{'T_O':>7}{'T_H':>7}{'T_O/T_H':>8}{'D_O':>7}{'+-':>6}{'D_GK':>7}"
  f"{'gOO1':>7}{'gOOmin':>7}{'gOO2':>7}{'gOHhb':>7}{'gHH':>7}")
for l in order:
    r = R[l]
    P(f"{name[l]:<26}{r['sim_ps']:7.1f}{r['T_all_K']:7.1f}{r['T_O_K']:7.1f}{r['T_H_K']:7.1f}"
      f"{r['T_O_K']/r['T_H_K']:8.3f}{r.get('D_O_1e-5cm2s', np.nan):7.2f}{r.get('D_O_block_sem', np.nan):6.2f}"
      f"{r.get('D_GK_com_2ps_1e-5cm2s', np.nan):7.2f}{r['gOO_peak1']:7.3f}{r['gOO_min1']:7.3f}"
      f"{r['gOO_peak2']:7.3f}{r['gOH_peak_hb']:7.3f}{r['gHH_peak_inter']:7.3f}")
P("D_O: O self-diffusion from the MSD slope (2-10 ps window, all origins), units 1e-5 cm^2/s, no")
P("finite-size correction; +- is the s.e.m. over 4 blocks. D_GK: Green-Kubo integral of the molecular")
P("COM VACF up to 2 ps. gOO1/gOOmin/gOO2: first max / first min / second max of g_OO; gOHhb: H-bond")
P("peak of g_OH (~1.8 A); gHH: intermolecular g_HH peak (~2.3 A).")
P("")
if "S" in R:
    P("== Relative to PET-MAD-S ==")
    s = R["S"]
    P(f"{'run':<26}{'D/D_S':>8}{'dgOO1 %':>9}{'dgOOmin %':>10}{'dgOHhb %':>10}{'T_O-T_H K':>11}{'T-300 K':>9}")
    for l in order:
        r = R[l]
        P(f"{name[l]:<26}{r.get('D_O_1e-5cm2s', np.nan)/s.get('D_O_1e-5cm2s', np.nan):8.2f}"
          f"{100*(r['gOO_peak1']/s['gOO_peak1']-1):9.1f}{100*(r['gOO_min1']/s['gOO_min1']-1):10.1f}"
          f"{100*(r['gOH_peak_hb']/s['gOH_peak_hb']-1):10.1f}{r['T_O_K']-r['T_H_K']:11.1f}{r['T_all_K']-300:9.1f}")
    P("")

# ---------------- CSV curves ------------------------------------------------------
def dump(fn, xkey, ykey, labs_):
    labs_ = [l for l in labs_ if ykey in C[l]]
    n = max(len(C[l][xkey]) for l in labs_)
    with open(os.path.join(out, fn), "w") as f:
        f.write(",".join(f"{xkey}_{l},{ykey}_{l}" for l in labs_) + "\n")
        for i in range(n):
            f.write(",".join((f"{C[l][xkey][i]:.6g},{C[l][ykey][i]:.6g}" if i < len(C[l][xkey]) else ",") for l in labs_) + "\n")
for k in ["gOO", "gOH", "gHH"]:
    dump(f"rdf_{k}.csv", "r", k, order)
dump("msd_O.csv", "msd_t", "msd", order)
dump("vacf_com.csv", "vacf_t", "vacf_com", order)
for k in ["all", "O", "H"]:
    dump(f"vdos_{k}.csv", "vdos_f", f"vdos_{k}", order)

# ---------------- figures ------------------------------------------------------------
def rdf_fig(labs_, fn, title):
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    for i, (k, xl) in enumerate([("gOO", (2.2, 7.5)), ("gOH", (1.3, 7.5)), ("gHH", (1.3, 7.5))]):
        for l in labs_:
            ax[i].plot(C[l]["r"], C[l][k], color=col[l], lw=1.6 if l == "S" else 1.1,
                       ls="--" if l == "gle_fm4" else "-", label=name[l])
        ax[i].set_xlim(*xl); ax[i].set_xlabel("r (Å)"); ax[i].set_ylabel(f"g_{k[1:]}(r)")
        ax[i].set_title(k[1:] + " RDF")
    ax[0].legend(fontsize=8); fig.suptitle(title); fig.tight_layout()
    fig.savefig(os.path.join(out, fn), dpi=130); plt.close(fig)
rdf_fig(nve, "rdf_nve.png", "Water 300 K, 128 H2O: NVE RDFs, FlashMD vs PET-MAD-S")
if "gle_fm4" in R:
    rdf_fig([l for l in ["S", "fm4", "gle_fm4"] if l in R], "rdf_gle.png",
            "RDF correction by the GLE thermostat (4 fs)")
    # zoom on first O-O shell
    fig, ax = plt.subplots(figsize=(5, 4))
    for l in [l for l in ["S", "fm2", "fm4", "gle_fm4"] if l in R]:
        ax.plot(C[l]["r"], C[l]["gOO"], color=col[l], ls="--" if l == "gle_fm4" else "-", label=name[l])
    ax.set_xlim(2.4, 3.8); ax.set_xlabel("r (Å)"); ax.set_ylabel("g_OO"); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(out, "rdf_OO_zoom.png"), dpi=130); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for l in order:
    ax[0].plot(C[l]["msd_t"], C[l]["msd"], color=col[l], ls="--" if l == "gle_fm4" else "-", label=name[l])
ax[0].set_xlim(0, 15); ax[0].set_ylim(0, None); ax[0].set_xlabel("t (ps)"); ax[0].set_ylabel("O MSD (Å²)")
ax[0].legend(fontsize=8)
taus = [R[l]["tau_fs"] for l in nve if l != "S"]
Ds = [R[l].get("D_O_1e-5cm2s", np.nan) for l in nve if l != "S"]
Es = [R[l].get("D_O_block_sem", 0) for l in nve if l != "S"]
ax[1].errorbar(taus, Ds, Es, fmt="o-", label="FlashMD NVE")
if "S" in R and "D_O_1e-5cm2s" in R["S"]:
    ax[1].axhspan(R["S"]["D_O_1e-5cm2s"] - R["S"].get("D_O_block_sem", 0),
                  R["S"]["D_O_1e-5cm2s"] + R["S"].get("D_O_block_sem", 0), color="k", alpha=0.15)
    ax[1].axhline(R["S"]["D_O_1e-5cm2s"], color="k", label="PET-MAD-S 0.5 fs")
if "gle_fm4" in R:
    ax[1].errorbar([4], [R["gle_fm4"].get("D_O_1e-5cm2s", np.nan)], [R["gle_fm4"].get("D_O_block_sem", 0)],
                   fmt="s", color=col["gle_fm4"], label="FlashMD 4 fs + GLE")
ax[1].set_xscale("log", base=2); ax[1].set_xlabel("stride τ (fs)"); ax[1].set_ylabel("D_O (1e-5 cm²/s)")
ax[1].legend(fontsize=8); fig.tight_layout(); fig.savefig(os.path.join(out, "msd_diffusion.png"), dpi=130); plt.close(fig)

fig, ax = plt.subplots(figsize=(6, 4))
for l in order:
    ax.plot(C[l]["vacf_t"], C[l]["vacf_com"], color=col[l], ls="--" if l == "gle_fm4" else "-", label=name[l])
ax.axhline(0, color="gray", lw=0.5); ax.set_xlim(0, 1); ax.set_xlabel("t (ps)"); ax.set_ylabel("COM VACF (norm.)")
ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(os.path.join(out, "vacf_com.png"), dpi=130); plt.close(fig)

fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
for i, k in enumerate(["all", "O", "H"]):
    for l in order:
        ax[i].plot(C[l]["vdos_f"], C[l][f"vdos_{k}"], color=col[l], lw=1, ls="--" if l == "gle_fm4" else "-", label=name[l])
    ax[i].set_xlim(0, 4200); ax[i].set_xlabel("ω (cm⁻¹)"); ax[i].set_title(f"VDOS ({k})")
ax[0].legend(fontsize=7); fig.tight_layout(); fig.savefig(os.path.join(out, "vdos.png"), dpi=130); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for l in order:
    t = C[l]["t"]; w = max(1, len(t) // 200)
    sm = np.convolve(C[l]["T_all"], np.ones(w) / w, mode="valid")
    ax[0].plot(t[:len(sm)], sm, color=col[l], ls="--" if l == "gle_fm4" else "-", label=name[l])
ax[0].axhline(300, color="gray", lw=0.5); ax[0].set_xlabel("t (ps)"); ax[0].set_ylabel("T (K, running mean)")
ax[0].legend(fontsize=7)
x = np.arange(len(order))
ax[1].bar(x - 0.2, [R[l]["T_O_K"] for l in order], 0.4, label="O")
ax[1].bar(x + 0.2, [R[l]["T_H_K"] for l in order], 0.4, label="H")
ax[1].axhline(300, color="k", lw=0.6); ax[1].set_xticks(x); ax[1].set_xticklabels(order, rotation=30)
ax[1].set_ylabel("per-species kinetic T (K)"); ax[1].legend(); ax[1].set_ylim(200, None)
fig.tight_layout(); fig.savefig(os.path.join(out, "temperatures.png"), dpi=130); plt.close(fig)

fig, ax = plt.subplots(figsize=(5.5, 4))
if rows:
    ax.plot([r[4] for r in rows], [r[2] for r in rows], "o")
    for r in rows:
        ax.annotate(r[0], (r[4], r[2]), fontsize=8)
    mx = max(max(r[4] for r in rows), max(r[2] for r in rows)) * 1.2
    ax.plot([0.5, mx], [0.5, mx], "k:", lw=0.8)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("paper speed-up vs PET-MAD-S (Table 1)")
    ax.set_ylabel("our speed-up vs PET-MAD-S (GB10)")
fig.tight_layout(); fig.savefig(os.path.join(out, "throughput_ratio.png"), dpi=130); plt.close(fig)

open(os.path.join(out, "summary_tables.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
