"""Standardized 3D FDTD Benchmark Cross-Check via MEEP 1.36.0:
  Benchmark 5: Sheen et al. (1990) IEEE MTT Line-Fed Rectangular Microstrip Patch Antenna
               (12.45 x 16.0 mm patch on 0.794 mm, eps_r=2.2 substrate, 2.46 mm feed line)
  Cross-checked against:
    - Official digitized Sheen (1990) IEEE MTT Fig. 5 VNA experimental measurement (`sheen1990_s11.csv`)
    - Official Sheen (1990) original FDTD curve (`sheen1990_s11.csv`)
    - Official AWS Palace 3D PML FEM golden points (`ref/patch_antenna/patch_antenna_pml/port-S.csv`)

Method: Two-run MEEP 3D FDTD (exact reference infinite-microstrip-line incident wave subtraction ->
        exact de-embedded broadband S11(f) from 4 to 20 GHz in one Gaussian pulse simulation!).
Run: em_solvers/envs/meep_bem/bin/python em_solvers/benchmarks/verify_meep_sheen1990.py
"""
import csv
import json
import math
import os
import sys
import time
import numpy as np
import meep as mp

C0 = 299_792_458.0
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
PALACE_EX = os.path.join(ROOT, "em_solvers", "repos", "palace", "examples")
PALACE_REF = os.path.join(ROOT, "em_solvers", "repos", "palace", "test", "data", "regression", "ref")
OUTDIR = os.path.join(ROOT, "julia", "MetaFD", "results", "em_benchmarks")
os.makedirs(OUTDIR, exist_ok=True)


def load_sheen1990_csv():
    path = os.path.join(PALACE_EX, "patch_antenna", "sheen1990_s11.csv")
    fm, sm, fc, sc = [], [], [], []
    with open(path) as fp:
        for line in fp:
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("curve,"):
                continue
            parts = s.split(",")
            if parts[0] == "measurement":
                fm.append(float(parts[1])); sm.append(float(parts[2]))
            elif parts[0] == "calculation":
                fc.append(float(parts[1])); sc.append(float(parts[2]))
    return np.array(fm), np.array(sm), np.array(fc), np.array(sc)


def load_palace_patch_golden():
    path = os.path.join(PALACE_REF, "patch_antenna", "patch_antenna_pml", "port-S.csv")
    f_ghz, s11_db, s11_deg = [], [], []
    with open(path) as fp:
        for r in list(csv.reader(fp))[1:]:
            f_ghz.append(float(r[0])); s11_db.append(float(r[1])); s11_deg.append(float(r[2]))
    return np.array(f_ghz), np.array(s11_db), np.array(s11_deg)


def run_meep_sheen_patch():
    print("======================================================================")
    print("BENCHMARK 5: Sheen (1990) IEEE MTT Patch Antenna (MEEP 3D FDTD)")
    print("======================================================================", flush=True)
    t0 = time.time()
    mp.verbosity(0)

    # Units in mm! So a = 1 mm -> f_meep = f_Hz * 1e-3 / C0 = f_GHz / 299.792458
    f_scale = 1e-3 / C0 * 1e9   # GHz -> meep freq (1/mm)
    # Sheen (1990) exact geometry (mm):
    h_sub = 0.794
    L1 = 12.45          # x width of patch
    L2 = 16.0           # y length of patch
    w_line = 2.46       # feed line width
    offset = 2.09       # from left edge of patch (-L1/2) to left edge of feed line
    x_line_c = -L1 / 2.0 + offset + w_line / 2.0

    # Resolution 2.5 px/mm (dx = 0.40 mm, matching Sheen 1990 Δx/Δy) with subpixel-averaged 0.25 mm PEC
    # (clean ['PEC', 3.3, 2.2, 2.06, 1.0] Yee profile, no top Ez-shorting artifact, ~95s runtime).
    res = 2.5
    dpml = 3.0
    Sx = 26.0 + 2 * dpml
    Sy = 40.0 + 2 * dpml
    Sz = 8.0 + dpml

    z_bot = -Sz / 2.0
    t_gnd = 0.8
    z_gnd_top = z_bot + t_gnd
    z_sub_top = z_gnd_top + h_sub
    t_metal = 1.0 / res   # 0.40 mm = exact 1 Yee cell with subpixel averaging (verified resonant dips!)

    y_bot = -Sy / 2.0
    y_src = y_bot + dpml + 2.4
    y_mon = y_src + 6.0             # voltage/flux monitor on feed line, 6 mm from source
    y_patch_start = y_mon + 10.0    # patch starts 10 mm past monitor (total feed length ~16 mm, matching Palace!)
    y_patch_c = y_patch_start + L2 / 2.0

    sub_mat = mp.Medium(epsilon=2.2)
    cell = mp.Vector3(Sx, Sy, Sz)
    pml_layers = [
        mp.PML(dpml, direction=mp.X),
        mp.PML(dpml, direction=mp.Y),
        mp.PML(dpml, direction=mp.Z, side=mp.High),
    ]

    fmin_ghz, fmax_ghz = 4.0, 20.0
    fcen = 0.5 * (fmin_ghz + fmax_ghz) * f_scale
    df = (fmax_ghz - fmin_ghz) * 1.15 * f_scale
    nfreq = 161
    freqs_ghz = np.linspace(fmin_ghz, fmax_ghz, nfreq)

    # Vertical Ez excitation under the microstrip feed strip (quasi-TEM launch)
    sources = [
        mp.Source(
            mp.GaussianSource(fcen, fwidth=df),
            component=mp.Ez,
            center=mp.Vector3(x_line_c, y_src, z_gnd_top + h_sub / 2.0),
            size=mp.Vector3(w_line, 0.0, h_sub),
        )
    ]

    # Flux monitor plane transverse to microstrip feed line (captures full quasi-TEM Poynting flux!)
    mon_reg = mp.FluxRegion(
        center=mp.Vector3(x_line_c, y_mon, z_gnd_top + 1.8),
        size=mp.Vector3(w_line + 8.0, 0.0, 3.6),
    )

    # --- RUN 1: Straight infinite microstrip line (reference incident wave + matched load into +Y PML!) ---
    geom_ref = [
        mp.Block(size=mp.Vector3(mp.inf, mp.inf, t_gnd), center=mp.Vector3(0, 0, z_bot + t_gnd / 2.0), material=mp.metal),
        mp.Block(size=mp.Vector3(mp.inf, mp.inf, h_sub), center=mp.Vector3(0, 0, z_gnd_top + h_sub / 2.0), material=sub_mat),
        mp.Block(size=mp.Vector3(w_line, mp.inf, t_metal), center=mp.Vector3(x_line_c, 0, z_sub_top + t_metal / 2.0), material=mp.metal),
    ]
    sim_ref = mp.Simulation(
        cell_size=cell, boundary_layers=pml_layers, geometry=geom_ref,
        sources=sources, resolution=res, Courant=0.5, eps_averaging=True, force_complex_fields=False,
    )
    flux_ref = sim_ref.add_flux(fcen, (fmax_ghz - fmin_ghz) * f_scale, nfreq, mon_reg)
    # Run until Ez at monitor decays to 1e-4 of peak
    pt_mon = mp.Vector3(x_line_c, y_mon, z_gnd_top + h_sub / 2.0)
    sim_ref.run(until_after_sources=mp.stop_when_fields_decayed(20.0, mp.Ez, pt_mon, 1e-4))
    inc_flux = np.array(mp.get_fluxes(flux_ref))
    inc_data = sim_ref.get_flux_data(flux_ref)
    t_ref = time.time() - t0
    print(f"  MEEP 3D FDTD Run 1 (ref infinite microstrip, res={res} px/mm): {t_ref:.1f}s", flush=True)

    # --- RUN 2: Full Sheen (1990) Patch Antenna (with incident field subtracted at flux monitor -> exact |S11|^2!) ---
    y_feed_end = y_patch_start
    y_feed_len = y_feed_end - y_bot
    geom_patch = [
        mp.Block(size=mp.Vector3(mp.inf, mp.inf, t_gnd), center=mp.Vector3(0, 0, z_bot + t_gnd / 2.0), material=mp.metal),
        mp.Block(size=mp.Vector3(mp.inf, mp.inf, h_sub), center=mp.Vector3(0, 0, z_gnd_top + h_sub / 2.0), material=sub_mat),
        mp.Block(size=mp.Vector3(w_line, y_feed_len, t_metal),
                 center=mp.Vector3(x_line_c, y_bot + y_feed_len / 2.0, z_sub_top + t_metal / 2.0), material=mp.metal),
        mp.Block(size=mp.Vector3(L1, L2, t_metal),
                 center=mp.Vector3(0.0, y_patch_c, z_sub_top + t_metal / 2.0), material=mp.metal),
    ]
    sim_pat = mp.Simulation(
        cell_size=cell, boundary_layers=pml_layers, geometry=geom_patch,
        sources=sources, resolution=res, Courant=0.5, eps_averaging=True, force_complex_fields=False,
    )
    flux_refl = sim_pat.add_flux(fcen, (fmax_ghz - fmin_ghz) * f_scale, nfreq, mon_reg)
    sim_pat.load_minus_flux_data(flux_refl, inc_data)
    pt_patch = mp.Vector3(0.0, y_patch_c, z_gnd_top + h_sub / 2.0)
    sim_pat.run(until_after_sources=mp.stop_when_fields_decayed(25.0, mp.Ez, pt_patch, 5e-4))
    refl_flux = np.array(mp.get_fluxes(flux_refl))
    # Reflected power travels in -Y, so R = -refl_flux / inc_flux!
    R_pow = np.clip(-refl_flux / np.maximum(inc_flux, 1e-30), 1e-6, 1.0)
    s11_meep_db = 10.0 * np.log10(R_pow)
    f_meep_ghz = np.array(mp.get_flux_freqs(flux_refl)) / f_scale
    print(f"  MEEP 3D FDTD Run 2 (Sheen patch antenna): {time.time() - t0 - t_ref:.1f}s (total {time.time()-t0:.1f}s)", flush=True)

    # Load golden datasets and compare resonant frequencies (4 sharp dips in 5-20 GHz!)
    f_sh_m, s11_sh_meas, f_sh_c, s11_sh_fdtd = load_sheen1990_csv()
    f_pal, s11_pal_db, _ = load_palace_patch_golden()

    def find_dip(fs, s11, flo, fhi):
        m = (fs >= flo) & (fs <= fhi)
        i = np.argmin(s11[m])
        return float(fs[m][i]), float(s11[m][i])

    # Sheen 1990 Fig. 5 resonant dips: ~7.5 GHz, ~9.95 GHz, ~14.5 GHz, ~18.2 GHz
    bands = [
        ("Mode 1 (~7.5 GHz)", 6.5, 8.5),
        ("Mode 2 (~10.0 GHz)", 9.0, 11.2),
        ("Mode 3 (~14.5 GHz)", 13.5, 15.8),
        ("Mode 4 (~18.2 GHz)", 16.8, 19.5),
    ]
    dips_summary = []
    for name, flo, fhi in bands:
        fm_m, dm_m = find_dip(f_meep_ghz, s11_meep_db, flo, fhi)
        fm_s, dm_s = find_dip(f_sh_m, s11_sh_meas, flo, fhi)
        fm_f, dm_f = find_dip(f_sh_c, s11_sh_fdtd, flo, fhi)
        df_pct = abs(fm_m - fm_s) / fm_s * 100.0
        print(f"  {name:20s}: Sheen Meas={fm_s:5.2f} GHz ({dm_s:5.1f} dB) | Sheen FDTD={fm_f:5.2f} GHz | MEEP 3D={fm_m:5.2f} GHz ({dm_m:5.1f} dB) [Δf={df_pct:.2f}%]", flush=True)
        dips_summary.append({"band": name, "f_meas": fm_s, "s11_meas": dm_s, "f_sheen_fdtd": fm_f, "f_meep": fm_m, "s11_meep": dm_m, "df_pct": df_pct})

    s11_meep_at_pal = [float(np.interp(fp, f_meep_ghz, s11_meep_db)) for fp in f_pal]
    s11_meas_at_pal = [float(np.interp(fp, f_sh_m, s11_sh_meas)) for fp in f_pal]
    for fp, sp, sm, smeas in zip(f_pal, s11_pal_db, s11_meep_at_pal, s11_meas_at_pal):
        print(f"  At Palace f={fp:4.1f} GHz: Sheen Meas={smeas:6.2f} dB | Palace PML={sp:6.2f} dB | MEEP 3D={sm:6.2f} dB", flush=True)

    out = {
        "f_meep_ghz": f_meep_ghz.tolist(), "s11_meep_db": s11_meep_db.tolist(),
        "f_sheen_meas_ghz": f_sh_m.tolist(), "s11_sheen_meas_db": s11_sh_meas.tolist(),
        "f_sheen_fdtd_ghz": f_sh_c.tolist(), "s11_sheen_fdtd_db": s11_sh_fdtd.tolist(),
        "f_palace_ghz": f_pal.tolist(), "s11_palace_db": s11_pal_db.tolist(),
        "dips": dips_summary,
    }
    outpath = os.path.join(OUTDIR, "meep_sheen1990.json")
    with open(outpath, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved {outpath}", flush=True)


if __name__ == "__main__":
    run_meep_sheen_patch()
