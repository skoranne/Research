"""Independent reference for MetaFD unit cells with MEEP 1.36 (2D, Ez polarisation).

Same layout as MetaFD.CellLayout: TiO2 ridge (n=2.40) of width w, height H on SiO2 (n=1.46),
period P along x (periodic), PML along y, broadband plane-wave pulse launched in the substrate,
zeroth-order complex transmission = x-averaged DFT of Ez on a monitor line, divided by the
bare-substrate run.  Output CSV: w,H,lambda,re,im.

usage: python unitcell_meep.py RES OUT.csv H w1 [w2 ...]     (w = P -> slab)
"""
import sys
import numpy as np
import meep as mp

res = int(sys.argv[1]); out = sys.argv[2]; H = float(sys.argv[3]); widths = [float(w) for w in sys.argv[4:]]
P, n_sub, n_pil = 0.3, 1.46, 2.40
t_pml, t_sub, Hmax, t_air, gap = 0.5, 0.6, 0.9, 0.8, 0.5
sy = 2 * t_pml + t_sub + Hmax + t_air
ybot = -sy / 2
y0 = ybot + t_pml + t_sub
ysrc = ybot + t_pml + 0.15
ymon = y0 + Hmax + gap
lams = np.round(np.arange(0.50, 0.7001, 0.01), 4)
freqs = 1.0 / lams
fcen, df = 1 / 0.6, 0.9
mp.verbosity(0)


def run(w):
    geom = [mp.Block(center=mp.Vector3(0, (ybot + y0) / 2 - 0.5), size=mp.Vector3(mp.inf, (y0 - ybot) + 1.0),
                     material=mp.Medium(index=n_sub))]
    if w > 0:
        geom.append(mp.Block(center=mp.Vector3(0, y0 + H / 2), size=mp.Vector3(w if w < P else mp.inf, H),
                             material=mp.Medium(index=n_pil)))
    src = [mp.Source(mp.GaussianSource(fcen, fwidth=df), component=mp.Ez, center=mp.Vector3(0, ysrc),
                     size=mp.Vector3(P, 0))]
    sim = mp.Simulation(cell_size=mp.Vector3(P, sy), resolution=res, boundary_layers=[mp.PML(t_pml, direction=mp.Y)],
                        geometry=geom, sources=src, k_point=mp.Vector3(0, 0), default_material=mp.air)
    dft = sim.add_dft_fields([mp.Ez], freqs, where=mp.Volume(center=mp.Vector3(0, ymon), size=mp.Vector3(P, 0)))
    sim.run(until_after_sources=mp.stop_when_fields_decayed(20, mp.Ez, mp.Vector3(0, ymon), 1e-8))
    a = np.array([np.mean(sim.get_dft_array(dft, mp.Ez, i)) for i in range(len(freqs))])
    sim.reset_meep()
    return a


ref = run(0.0)
with open(out, "w") as f:
    f.write("w,H,lambda,re,im\n")
    for w in widths:
        t = run(w) / ref
        for lam, v in zip(lams, t):
            f.write(f"{w},{H},{lam},{v.real:.8f},{v.imag:.8f}\n")
        print(f"w={w} H={H} t(0.6)={t[10]:.5f}", flush=True)
