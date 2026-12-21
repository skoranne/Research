#!/usr/bin/env python3
"""make_nac.py OUTDIR -> OUTDIR/nac.json: approximate LiNbO3 NAC parameters for phonopy/phono3py.
Born charges: diagonal paraelectric-phase DFT values (Khedidji, Amoroso & Djani, arXiv:2010.13091, Table III):
Li (1.15, 1.15, 1.10), Nb (8.33, 8.33, 9.19); O = -(Li + Nb)/3 per Cartesian component (charge neutrality).
eps_inf: DFPT ferroelectric phase (Bernhardt et al., arXiv:2403.17594, Table 3): 5.51 (perp), 5.35 (par).
Symmetrised (site symmetry + acoustic sum rule) with phonopy.  Cartesian z must be the c axis (checked)."""
import json, os, sys
import numpy as np
import ph3tools as T
from phonopy.structure.symmetry import symmetrize_borns_and_epsilon
d = sys.argv[1]
ph3 = T.load(d)
prim = ph3.primitive
cell = np.array(prim.cell)
assert np.allclose(cell[:, 2], cell[0, 2]) and np.ptp(np.linalg.norm(cell[:, :2], axis=1)) < 1e-6, "c axis not along z"
Z = {"Li": [1.15, 1.15, 1.10], "Nb": [8.33, 8.33, 9.19]}
Z["O"] = [-(Z["Li"][i] + Z["Nb"][i]) / 3 for i in range(3)]
born = np.array([np.diag(Z[s]) for s in prim.symbols])
eps = np.diag([5.51, 5.51, 5.35])
b2, e2 = symmetrize_borns_and_epsilon(born, eps, prim)
json.dump(dict(born=b2.tolist(), dielectric=e2.tolist(), note=__doc__), open(os.path.join(d, "nac.json"), "w"), indent=1)
T.log(d, f"# NAC (approximate, paraelectric BECs, DFPT eps_inf): Li zz {b2[[i for i,s in enumerate(prim.symbols) if s=='Li'][0]][2,2]:.3f}, "
         f"Nb zz {b2[[i for i,s in enumerate(prim.symbols) if s=='Nb'][0]][2,2]:.3f}; eps_inf {np.diag(e2).round(3).tolist()}")
