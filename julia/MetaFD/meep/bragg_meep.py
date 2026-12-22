"""Independent MEEP 1.36 reference for the Kronos gallery Bragg mirror (src/gallery.jl, scripts/85_kronos_gallery.jl).

1D, normal incidence: air | (ZnS 2.32 / MgF2 1.38) x 5, quarter-wave at 550 nm | glass 1.5, lossless,
PML at both ends (the glass runs into its PML, so there is no back surface). Reflectance from the flux
in front of the coating with the empty-run fields subtracted (load_minus_flux_data), transmittance from
the flux in the glass, both over the incident flux of the empty run. The exact spectrum is the
characteristic-matrix result. Output CSV: lambda,R,T,R_exact,T_exact.

usage: OMP_NUM_THREADS=1 python bragg_meep.py RES OUT.csv      (RES in pixels per um, e.g. 500)
"""
import sys
import time
import numpy as np
import meep as mp

res = int(sys.argv[1]); out = sys.argv[2]
lam0, nH, nL, ns, n0, pairs = 0.55, 2.32, 1.38, 1.5, 1.0, 5
dH, dL = lam0 / 4 / nH, lam0 / 4 / nL
total = pairs * (dH + dL)
dpml, pad = 0.5, 0.4
sz = dpml + pad + total + pad + dpml
z0 = -sz / 2 + dpml + pad                     # air side of the coating
lams = np.round(np.arange(0.40, 0.7501, 0.005), 4)
freqs = 1.0 / lams
mp.verbosity(0)


def exact(lam):
    M = np.eye(2, dtype=complex)
    for _ in range(pairs):
        for n, t in ((nH, dH), (nL, dL)):
            d = 2 * np.pi * n * t / lam
            M = M @ np.array([[np.cos(d), 1j * np.sin(d) / n], [1j * n * np.sin(d), np.cos(d)]])
    B = M[0, 0] + M[0, 1] * ns; C = M[1, 0] + M[1, 1] * ns
    return abs((n0 * B - C) / (n0 * B + C)) ** 2, 4 * n0 * ns / abs(n0 * B + C) ** 2


def run(structure, minus=None):
    geom = []
    if structure:
        z = z0
        for _ in range(pairs):
            for n, t in ((nH, dH), (nL, dL)):
                geom.append(mp.Block(size=mp.Vector3(mp.inf, mp.inf, t), center=mp.Vector3(0, 0, z + t / 2), material=mp.Medium(index=n)))
                z += t
        geom.append(mp.Block(size=mp.Vector3(mp.inf, mp.inf, sz), center=mp.Vector3(0, 0, z + sz / 2), material=mp.Medium(index=ns)))
    sim = mp.Simulation(cell_size=mp.Vector3(0, 0, sz), dimensions=1, resolution=res, geometry=geom,
                        boundary_layers=[mp.PML(dpml)], default_material=mp.Medium(index=n0),
                        sources=[mp.Source(mp.GaussianSource(1 / lam0, fwidth=1.6), component=mp.Ex, center=mp.Vector3(0, 0, z0 - 0.75 * pad))])
    refl = sim.add_flux(freqs, mp.FluxRegion(center=mp.Vector3(0, 0, z0 - 0.5 * pad)))
    tran = sim.add_flux(freqs, mp.FluxRegion(center=mp.Vector3(0, 0, z0 + total + 0.5 * pad)))
    if minus is not None:
        sim.load_minus_flux_data(refl, minus)
    sim.run(until_after_sources=mp.stop_when_fields_decayed(20, mp.Ex, mp.Vector3(0, 0, z0 + total + 0.5 * pad), 1e-10))
    return np.array(mp.get_fluxes(refl)), np.array(mp.get_fluxes(tran)), sim.get_flux_data(refl), sim.meep_time()


t0 = time.time()
inc, _, data, _ = run(False)
r, t, _, tend = run(True, data)
R, T = -r / inc, t / inc
ex = np.array([exact(l) for l in lams])
np.savetxt(out, np.column_stack([lams, R, T, ex[:, 0], ex[:, 1]]), delimiter=",", header="lambda,R,T,R_exact,T_exact", comments="")
i0 = int(np.argmin(abs(lams - lam0)))
print("res %d  cells %d  R(550) %.5f %%  R/R_exact %.5f  max|R-R_exact| %.2e  max|R+T-1| %.2e  t_end %.0f  wall %.1f s"
      % (res, round(sz * res), 100 * R[i0], R[i0] / ex[i0, 0], abs(R - ex[:, 0]).max(), abs(R + T - 1).max(), tend, time.time() - t0))
