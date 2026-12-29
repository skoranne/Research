#!/usr/bin/env python3
"""Pictures of the layout for the paper:   python3 draw_layout.py out/billiard ../LaTeX/billiards_layout   -> <...>.png (whole die) and, for one cavity, <...>_cavity.png"""
import sys
import gdstk, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

C = {(15, 0): ("#a8dadc", 0.75), (5, 0): ("#c4622d", 1.0), (30, 0): ("#8fb996", 0.9), (11, 0): ("#c9ced6", 0.9),
     (13, 0): ("#9aa3b5", 0.55), (10, 0): ("#d1495b", 1.0), (14, 0): ("#6b7280", 0.5), (1, 0): ("#1f5fa8", 1.0)}
c = gdstk.read_gds(sys.argv[1] + ".gds").top_level()[0]; P = {}
for p in c.get_polygons(): P.setdefault((p.layer, p.datatype), []).append(p.points)

def pic(box, size, name, lw, cu_lw, htr=1.0):
    f, a = plt.subplots(figsize=size, dpi=300); a.set_position([0, 0, 1, 1])
    for k in ((13, 0), (11, 0), (14, 0), (15, 0), (30, 0), (10, 0), (1, 0), (5, 0)):
        w = lw if k == (1, 0) else 2.2 if k == (10, 0) else cu_lw if k == (5, 0) else 0.0
        a.add_collection(PolyCollection(P.get(k, []), facecolors=C[k][0], alpha=htr if k == (10, 0) else C[k][1], edgecolors=C[k][0], linewidths=w))
    a.set_xlim(box[0], box[2]); a.set_ylim(box[1], box[3]); a.set_aspect("equal"); a.axis("off"); f.savefig(name, facecolor="white"); plt.close(f)

d = P[(99, 0)][0]
dx, dy = d[:, 0].max() - d[:, 0].min(), d[:, 1].max() - d[:, 1].min()
pic((d[:, 0].min(), d[:, 1].min(), d[:, 0].max(), d[:, 1].max()), (7.2, round(7.2 * dy / dx, 2)), sys.argv[2] + ".png", 0.65, 0.9)
if len(P[(5, 0)]) > 20: sys.exit()                                                       # four cavities: the whole die only
cu_pts = [pt for poly in P[(5, 0)] for pt in poly]
r_cav = max(abs(x) for x, _ in cu_pts)
span = max(130.0, r_cav + 95.0)
pic((-span, -span * 0.92, span, span * 1.02), (3.6, 3.49), sys.argv[2] + "_cavity.png", 0.35, 1.4, 0.18)      # the heater over the cavity is shown as a veil
