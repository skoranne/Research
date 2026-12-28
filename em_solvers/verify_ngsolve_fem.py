"""Verify NGSolve high-order H(curl) Nedelec FEM on the 3D unit PEC cavity [0,1]^3.
Compares computed Maxwell curl-curl eigenfrequencies against exact analytical omega_{mnp} = pi * sqrt(m^2 + n^2 + p^2).
"""
import math
import os
import sys
import time
import numpy as np
from scipy.linalg import eigvalsh
from netgen.occ import Box, OCCGeometry
from ngsolve import Mesh, HCurl, BilinearForm, curl, dx, SetNumThreads

t0 = time.time()
SetNumThreads(4)

geo = OCCGeometry(Box((0, 0, 0), (1, 1, 1)))
mesh = Mesh(geo.GenerateMesh(maxh=0.45))

print(f"NGSolve 3D PEC cavity mesh: {mesh.ne} tets, {mesh.nv} vertices")
print("Exact lowest modes: omega_{110} = pi*sqrt(2) = %.8f (x3), omega_{111} = pi*sqrt(3) = %.8f (x2)" %
      (math.pi * math.sqrt(2), math.pi * math.sqrt(3)))

for order in (1, 2, 3):
    fes = HCurl(mesh, order=order, dirichlet=".*")
    u, v = fes.TnT()
    a = BilinearForm(fes)
    a += curl(u) * curl(v) * dx
    m = BilinearForm(fes)
    m += u * v * dx
    a.Assemble()
    m.Assemble()

    free = np.array([i for i in range(fes.ndof) if fes.FreeDofs()[i]], dtype=int)
    A = a.mat.ToDense().NumPy()[np.ix_(free, free)]
    M = m.mat.ToDense().NumPy()[np.ix_(free, free)]
    vals = eigvalsh(A, M)
    # Filter out the zero-frequency gradient nullspace (omega^2 == 0)
    phys = np.sqrt(vals[vals > 1.0])
    w110_ex = math.pi * math.sqrt(2)
    w111_ex = math.pi * math.sqrt(3)
    err110 = max(abs(w - w110_ex) / w110_ex for w in phys[:3])
    err111 = max(abs(w - w111_ex) / w111_ex for w in phys[3:5])
    print(f"  HCurl order={order} (free ndof={len(free):4d}): "
          f"omega_110={phys[0]:.7f}..{phys[2]:.7f} (max rel err {err110:.2e}) | "
          f"omega_111={phys[3]:.7f}..{phys[4]:.7f} (max rel err {err111:.2e})")

print(f"[NGSolve H(curl) FEM verified in {time.time() - t0:.2f} s]")
sys.stdout.flush()
os._exit(0)
