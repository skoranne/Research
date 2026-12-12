"""Independent MEEP 1.36 reference for the MetaFD TE_z Au nanorod (scripts/30_gold.jl).

2D, TE in the cylinder sense (E perpendicular to the rod axis z: Ex, Ey, Hz), plane-wave pulse
along +x with E || y from an integrated line source through the PML, PML on all sides.
Scattering = net flux of the scattered field through a closed box (empty run subtracted with
load_minus_flux_data), absorption = -net flux of the total field, intensity from the empty run.
Material: MEEP's Au (Rakic 1998 Lorentz-Drude, mp.materials.Au) -- the same reference model the
MetaFD Drude+2CP fit was made to.  Output CSV: lambda,Qext,Qabs,Qsca  (Q = C/(2r)).

usage: OMP_NUM_THREADS=1 python au_rod_meep.py RES R_um N_HOST OUT.csv
"""
import sys
import time
import numpy as np
import meep as mp
from meep.materials import Au

res = int(sys.argv[1]); r = float(sys.argv[2]); nh = float(sys.argv[3]); out = sys.argv[4]
dpml, pad, boxm = 0.25, 0.05, 0.015
hb = r + boxm                       # half size of the flux box
s = 2 * (hb + pad + dpml)
lams = np.round(np.arange(0.40, 0.9001, 0.005), 4)
freqs = 1.0 / lams
fcen, df = 1 / 0.6, 2.0
mp.verbosity(0)
host = mp.Medium(index=nh)
xsrc = -hb - pad / 2


def box(sim):
    regs = [mp.FluxRegion(center=mp.Vector3(hb, 0), size=mp.Vector3(0, 2 * hb), weight=+1),
            mp.FluxRegion(center=mp.Vector3(-hb, 0), size=mp.Vector3(0, 2 * hb), weight=-1),
            mp.FluxRegion(center=mp.Vector3(0, hb), size=mp.Vector3(2 * hb, 0), weight=+1),
            mp.FluxRegion(center=mp.Vector3(0, -hb), size=mp.Vector3(2 * hb, 0), weight=-1)]
    return sim.add_flux(freqs, *regs)


def make(geom):
    src = [mp.Source(mp.GaussianSource(fcen, fwidth=df, is_integrated=True), component=mp.Ey,
                     center=mp.Vector3(xsrc, 0), size=mp.Vector3(0, s))]
    return mp.Simulation(cell_size=mp.Vector3(s, s), resolution=res, boundary_layers=[mp.PML(dpml)],
                         sources=src, geometry=geom, default_material=host)


T_after = 30.0
t0 = time.time()
sim = make([])
inten = sim.add_flux(freqs, mp.FluxRegion(center=mp.Vector3(-hb, 0), size=mp.Vector3(0, 2 * hb)))
bx = box(sim)
sim.run(until_after_sources=T_after)
I0 = np.array(mp.get_fluxes(inten)) / (2 * hb)
bdata = sim.get_flux_data(bx)
sim.reset_meep()
t1 = time.time()

sim = make([mp.Cylinder(radius=r, height=mp.inf, center=mp.Vector3(), material=Au)])
sca = box(sim)
sim.load_minus_flux_data(sca, bdata)
ab = box(sim)
sim.run(until_after_sources=T_after)
Csca = np.array(mp.get_fluxes(sca)) / I0
Cabs = -np.array(mp.get_fluxes(ab)) / I0
t2 = time.time()
with open(out, "w") as f:
    f.write("lambda,Qext,Qabs,Qsca\n")
    for lam, a, b in zip(lams, Cabs, Csca):
        f.write(f"{lam},{(a + b) / (2 * r):.8f},{a / (2 * r):.8f},{b / (2 * r):.8f}\n")
k = int(np.argmax(Cabs + Csca))
print(f"res={res} r={r} nh={nh} cells={int(s * res)}^2 empty {t1 - t0:.1f}s rod {t2 - t1:.1f}s "
      f"peak lambda={lams[k]} Qext={(Cabs[k] + Csca[k]) / (2 * r):.4f}", flush=True)
