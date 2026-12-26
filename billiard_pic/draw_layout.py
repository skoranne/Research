#!/usr/bin/env python3
"""Pictures of the layout for the paper:   python3 draw_layout.py out/billiard ../LaTeX/billiards_layout   -> <...>.png (whole die), <...>_cavity.png"""
import sys
import gdstk, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
C = {(5, 0): ("#c4622d", 1.0), (30, 0): ("#8fb996", 0.9), (11, 0): ("#c9ced6", 0.9), (13, 0): ("#9aa3b5", 0.55), (10, 0): ("#d1495b", 1.0), (14, 0): ("#6b7280", 0.5), (1, 0): ("#1f5fa8", 1.0)}
c = gdstk.read_gds(sys.argv[1] + ".gds").top_level()[0]; P = {}
for p in c.get_polygons(): P.setdefault((p.layer, p.datatype), []).append(p.points)
def pic(box, size, name, lw):
    f, a = plt.subplots(figsize=size, dpi=300); a.set_position([0, 0, 1, 1])
    for k in ((13, 0), (11, 0), (14, 0), (30, 0), (10, 0), (5, 0), (1, 0)): a.add_collection(PolyCollection(P.get(k, []), facecolors=C[k][0], alpha=C[k][1], edgecolors=C[k][0], linewidths=lw if k == (1, 0) else 2.4 if k == (10, 0) else 0.0))
    a.set_xlim(box[0], box[2]); a.set_ylim(box[1], box[3]); a.set_aspect("equal"); a.axis("off"); f.savefig(name, facecolor="white"); plt.close(f)
d = P[(99, 0)][0]; pic((d[:, 0].min(), d[:, 1].min(), d[:, 0].max(), d[:, 1].max()), (7.2, 5.11), sys.argv[2] + ".png", 0.7); pic((-130, -110, 130, 140), (3.6, 3.46), sys.argv[2] + "_cavity.png", 0.3)
