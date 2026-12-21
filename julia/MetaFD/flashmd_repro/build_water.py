"""Build 128 H2O in a 15.66 A cubic box (0.997 g/cm^3), as in arXiv 2612.20905 Sec. III.1.
Molecules are placed on random sites of a 6x6x6 grid with random orientations, rejecting
orientations that bring an atom closer than 1.5 A to another molecule.
Usage: python build_water.py OUT.xyz [seed]"""
import sys
import numpy as np
import ase
import ase.io
from scipy.spatial.transform import Rotation

out = sys.argv[1]
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
L, N = 15.66, 128
d, th = 0.9572, np.deg2rad(104.52)
mol = np.array([[0, 0, 0], [d, 0, 0], [d * np.cos(th), d * np.sin(th), 0]])
mol -= mol.mean(0) * 0  # keep O at origin
n = 6
sites = (np.array(np.meshgrid(*[np.arange(n)] * 3, indexing="ij")).reshape(3, -1).T + 0.5) * L / n
sites = sites[rng.permutation(len(sites))[:N]]
pos = []


def mind(x, others):
    if len(others) == 0:
        return 9.0
    dd = x[:, None, :] - np.asarray(others)[None]
    dd -= L * np.round(dd / L)
    return np.sqrt((dd ** 2).sum(-1)).min()


for s in sites:
    for _ in range(500):
        R = Rotation.random(random_state=rng.integers(1 << 31)).as_matrix()
        x = s + (rng.normal(size=3) * 0.2) + mol @ R.T
        if mind(x, pos) > 1.5:
            break
    else:
        raise RuntimeError("placement failed")
    pos.extend(x)
atoms = ase.Atoms("OH2" * N, positions=np.array(pos), cell=[L] * 3, pbc=True)
atoms.wrap()
print("density g/cm3:", atoms.get_masses().sum() / ase.units.mol / (L * 1e-8) ** 3)
ase.io.write(out, atoms)
