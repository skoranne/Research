"""Independent MEEP 1.36 check of the MetaFD D=20 um cylindrical metalens (2D, Ez).

Same layout as MetaFD.LensLayout: ridges (n=2.40, height H) on SiO2 (n=1.46), widths from
results/metalens/widths_D20.csv, plane wave from the substrate at lambda=0.6 um, PML all round.
Prints focal distance (from pillar tops), focal-line FWHM, and writes the on-axis/focal-line
intensities to OUT.npz.

usage: python lens_meep.py RES H widths.csv OUT.npz
"""
import sys
import numpy as np
import meep as mp

res = int(sys.argv[1]); H = float(sys.argv[2]); wfile = sys.argv[3]; out = sys.argv[4]
xw = np.loadtxt(wfile, delimiter=",")
xs, ws = xw[:, 0], xw[:, 1]
P, n_sub, n_pil, lam = 0.3, 1.46, 2.40, 0.6
t_pml, t_sub, margin, z_air = 1.0, 0.8, 2.0, 14.0
D = len(ws) * P
sx = D + 2 * margin + 2 * t_pml
sy = 2 * t_pml + t_sub + H + z_air
ybot = -sy / 2
y0 = ybot + t_pml + t_sub            # pillar base
ytop = y0 + H
mp.verbosity(0)
geom = [mp.Block(center=mp.Vector3(0, (ybot + y0) / 2), size=mp.Vector3(mp.inf, y0 - ybot), material=mp.Medium(index=n_sub))]
for x, w in zip(xs, ws):
    geom.append(mp.Block(center=mp.Vector3(x, y0 + H / 2), size=mp.Vector3(w, H), material=mp.Medium(index=n_pil)))
f = 1 / lam
src = [mp.Source(mp.ContinuousSource(f, width=8 / f / 3), component=mp.Ez, center=mp.Vector3(0, ybot + t_pml + 0.2),
                 size=mp.Vector3(sx, 0))]
sim = mp.Simulation(cell_size=mp.Vector3(sx, sy), resolution=res, boundary_layers=[mp.PML(t_pml)], geometry=geom,
                    sources=src, default_material=mp.air)
T = 8 / f + t_sub * n_sub + H * n_pil + z_air + 2.0 + 6 / f
sim.run(until=T)
reg = mp.Volume(center=mp.Vector3(0, (ytop + 0.1 + sy / 2 - t_pml) / 2), size=mp.Vector3(sx - 2 * t_pml, (sy / 2 - t_pml) - ytop - 0.1))
dft = sim.add_dft_fields([mp.Ez], [f], where=reg)
sim.run(until=6 / f)
Ez = sim.get_dft_array(dft, mp.Ez, 0)          # (nx, ny)
(xa, ya, za, wa) = sim.get_array_metadata(dft_cell=dft)
xa = np.array(xa); ya = np.array(ya)
I = np.abs(Ez) ** 2
i0 = np.argmin(np.abs(xa))
sel = ya > ytop + 0.1
jf = np.argmax(np.where(sel, I[i0, :], 0))
yf = ya[jf] - ytop
line = I[:, jf]; half = line[i0] / 2
il = i0
while il > 0 and line[il] > half: il -= 1
ir = i0
while ir < len(line) - 1 and line[ir] > half: ir += 1
xl = np.interp(half, [line[il], line[il + 1]], [xa[il], xa[il + 1]])
xr = np.interp(half, [line[ir], line[ir - 1]], [xa[ir], xa[ir - 1]])
print(f"MEEP res={res}: focal distance {yf:.3f} um, FWHM {xr - xl:.3f} um, grid {len(xa)}x{len(ya)}", flush=True)
np.savez(out, xa=xa, ya=ya - ytop, axis=I[i0, :], line=line, yf=yf, fwhm=xr - xl)
