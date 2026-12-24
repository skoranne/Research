#!/usr/bin/env python3
"""Picture of the integrator layout (../out/pd_int.png)."""
import os
import gdstk, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "out"); c = gdstk.read_gds(O + "/pd_int.gds").top_level()[0]; by = {}
for p in c.get_polygons(): by.setdefault((p.layer, p.datatype), []).append([(y, x) for x, y in p.points])
fig, ax = plt.subplots(figsize=(13, 6.6))
for k, col, lab, al in (((64, 20), "#dddddd", "n well", .7), ((65, 20), "#4caf50", "diffusion", .8), ((66, 20), "#d32f2f", "poly", .8), ((68, 20), "#7aa6e8", "metal 1", .6), ((69, 20), "#b07ad0", "metal 2", .6), ((70, 20), "#e8a33d", "metal 3", .45), ((89, 44), "#1f6f6f", "capacitor plate", .5), ((71, 20), "#555555", "metal 4", .35)):
    ax.add_collection(PolyCollection(by.get(k, []), facecolors=col, alpha=al)); ax.plot([], [], color=col, lw=6, label=lab)
for t, y, x in (("output n", 77, -15), ("output p", 77, 5), ("reference", 77, 25)): ax.text(y, x, t, ha="center", va="center", color="white", fontsize=11, rotation=90)
ax.text(120, 9, "to the photodiode pad", ha="center"); ax.set_xlim(0, 151); ax.set_ylim(-36, 36); ax.set_aspect("equal"); ax.set_xlabel("um"); ax.set_ylabel("um"); ax.legend(loc="upper center", bbox_to_anchor=(.5, -.1), ncol=8, frameon=False, fontsize=9)
fig.savefig(O + "/pd_int.png", dpi=110, bbox_inches="tight")
