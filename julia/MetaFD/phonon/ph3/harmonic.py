#!/usr/bin/env python3
"""harmonic.py OUTDIR [--nac NAC.json] -- harmonic validation of MLIP FC2 (phonopy part of a phono3py run).

Writes OUTDIR/harmonic.json and OUTDIR/log.txt lines:
  * Gamma-point frequencies (cm^-1) with irreducible-representation labels (TO; with NAC also LO along c and along a),
  * acoustic sound velocities from the slope of the acoustic branches near Gamma along crystal x, y, z (Cartesian),
  * band structure along a seekpath-free path for R3c / generic (Gamma-Z-F-Gamma-L), DOS max frequency.
"""
import argparse
import json
import os

import numpy as np

import ph3tools as T

THz2cm = 33.35641


def main():
    p = argparse.ArgumentParser()
    p.add_argument("outdir"); p.add_argument("--nac", default=None); p.add_argument("--tag", default="")
    o = p.parse_args()
    ph3 = T.load(o.outdir, o.nac)
    ph = ph3.phonon if hasattr(ph3, "phonon") else None
    from phonopy import Phonopy
    from phonopy.structure.atoms import PhonopyAtoms
    phn = Phonopy(PhonopyAtoms(symbols=ph3.unitcell.symbols, cell=ph3.unitcell.cell,
                               scaled_positions=ph3.unitcell.scaled_positions),
                  supercell_matrix=ph3.phonon_supercell_matrix, primitive_matrix=ph3.primitive_matrix)
    phn.force_constants = ph3.fc2
    if o.nac:
        phn.nac_params = ph3.nac_params
    res = {}
    # Gamma irreps (TO, no NAC direction)
    phn.set_irreps([0, 0, 0], degeneracy_tolerance=1e-3)
    irr = phn.irreps
    rows = []
    labs = irr._ir_labels if getattr(irr, "_ir_labels", None) is not None else [None] * len(irr._degenerate_sets)
    for deg, lab in zip(irr._degenerate_sets, labs):
        f = irr._freqs[deg[0]] * THz2cm
        rows.append((float(f), len(deg), str(lab)))
    res["gamma_TO"] = rows
    T.log(o.outdir, f"# harmonic{o.tag}: Gamma modes (cm^-1, degeneracy, irrep): " + "; ".join(f"{f:.1f}/{d}/{l}" for f, d, l in rows))
    # LO along c and along a (NAC direction)
    if o.nac:
        rec = np.linalg.inv(phn.primitive.cell)          # columns: reciprocal vectors (no 2pi)
        for name, dcart in (("c", [0, 0, 1.0]), ("a", [1.0, 0, 0])):
            qred = np.dot(phn.primitive.cell, dcart)          # reduced q direction (q_red = A q_cart)
            phn.run_qpoints([[0, 0, 0]], nac_q_direction=qred, with_eigenvectors=False)
            fq = phn.get_qpoints_dict()["frequencies"][0] * THz2cm
            res[f"gamma_nac_{name}"] = fq.tolist()
            T.log(o.outdir, f"  Gamma with NAC q || {name}: " + " ".join(f"{x:.1f}" for x in fq))
    # sound velocities from small-q slopes (Cartesian directions)
    vel = {}
    for name, dcart in (("x", [1.0, 0, 0]), ("y", [0, 1.0, 0]), ("z", [0, 0, 1.0])):
        dq = 0.01                                    # 1/A (cartesian, no 2pi)
        qcart = np.array(dcart) * dq
        qred = np.dot(phn.primitive.cell, qcart)
        phn.run_qpoints([qred], nac_q_direction=qred if o.nac else None)
        f = np.sort(phn.get_qpoints_dict()["frequencies"][0][:3]) * 1e12      # Hz
        v = f / (dq * 1e10)                          # m/s  (omega = v k: f = v q with q in 1/m without 2pi)
        vel[name] = v.tolist()
    res["sound_velocities"] = vel
    T.log(o.outdir, "  sound velocities (ST, FT, L) m/s from FC2: " + " | ".join(f"{k}: " + " ".join(f"{x:.0f}" for x in v) for k, v in vel.items()))
    # DOS and dispersion
    phn.run_mesh([24, 24, 24])
    phn.run_total_dos(freq_pitch=0.05)
    d = phn.get_total_dos_dict()
    res["dos"] = dict(f=d["frequency_points"].tolist(), g=d["total_dos"].tolist())
    fmesh = phn.get_mesh_dict()["frequencies"]
    res["fmax_THz"] = float(fmesh.max()); res["fmin_THz"] = float(fmesh.min())
    res["acoustic_max_THz"] = float(np.sort(fmesh, axis=1)[:, :3].max())
    T.log(o.outdir, f"  mesh 24^3: f range {fmesh.min():.3f} .. {fmesh.max():.3f} THz ({fmesh.max() * THz2cm:.0f} cm^-1); acoustic max {res['acoustic_max_THz']:.2f} THz")
    # path (reduced coords of the primitive reciprocal lattice); hexagonal-like path in rhombohedral setting
    pts = dict(G=[0, 0, 0], Z=[0.5, 0.5, 0.5], L=[0.5, 0, 0], F=[0.5, 0.5, 0])
    path = [("G", "Z"), ("Z", "F"), ("F", "G"), ("G", "L")]
    bands = []
    for a, b in path:
        bands.append([np.array(pts[a]) + (np.array(pts[b]) - np.array(pts[a])) * t for t in np.linspace(0, 1, 41)])
    phn.run_band_structure(bands, with_eigenvectors=False)
    bd = phn.get_band_structure_dict()
    res["band"] = dict(labels=[a for a, _ in path] + [path[-1][1]], distances=[np.asarray(x).tolist() for x in bd["distances"]],
                       frequencies=[np.asarray(x).tolist() for x in bd["frequencies"]])
    json.dump(res, open(os.path.join(o.outdir, f"harmonic{o.tag}.json"), "w"))


if __name__ == "__main__":
    main()
