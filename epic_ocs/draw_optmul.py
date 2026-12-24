#!/usr/bin/env python3
"""Picture of one optical multiplier (out/optmul.png)."""
import os
import gdstk, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"); c = [x for x in gdstk.read_gds(O + "/optmul.gds").cells if x.name == "optical_mul8"][0]; by = {}
for p in c.get_polygons(): by.setdefault((p.layer, p.datatype), []).append(p.points)
(x0, y0), (x1, y1) = c.bounding_box(); fig, ax = plt.subplots(figsize=(16, 5.4))
for k, col, lab, al, lw in (((11, 0), "#e8c46a", "electrodes", .9, .1), ((1, 0), "#1f4fa8", "waveguides", 1, .8), ((10, 0), "#d9730d", "heaters (90 deg)", 1, 1), ((30, 0), "#c00000", "photodiodes", 1, 1)):
    ax.add_collection(PolyCollection(by.get(k, []), facecolors=col, edgecolors=col, linewidths=lw, alpha=al)); ax.plot([], [], color=col, lw=6, label=lab)
xm = sum(p[:, 0].mean() for p in by[(11, 0)][:4]) / 4
for t, y in (("a high", 375), ("a low", 125), ("b high (sign changes)", -125), ("b low (sign changes)", -375)): ax.text(1900, y, t, ha="center", va="center", fontsize=11, bbox=dict(fc="white", ec="none", alpha=.85))
for t, y in (("aH x bH", 375), ("aH x bL", 125), ("aL x bH", -125), ("aL x bL", -375)): ax.text(x1 + 30, y, t, va="center", fontsize=11)
ax.set_xlim(x0 - 30, x1 + 420); ax.set_ylim(y0 - 40, y1 + 40); ax.set_aspect("equal"); ax.set_xlabel("um"); ax.set_ylabel("um"); ax.set_title("Optical 8 x 8 bit mantissa multiplier, virtual kit sp90v"); ax.legend(loc="upper center", bbox_to_anchor=(.5, -.12), ncol=4, frameon=False)
fig.savefig(O + "/optmul.png", dpi=120, bbox_inches="tight")
