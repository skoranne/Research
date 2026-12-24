#!/usr/bin/env python3
"""Pictures of the summing optical multiplier: the 8 x 8 cell array and one cell (out/dot8.png).   python3 draw_dot.py [dot8iq]"""
import os, sys
import gdstk, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"); NM = sys.argv[1] if len(sys.argv) > 1 else "dot8"; IQ = NM.endswith("iq"); c = gdstk.read_gds(O + "/" + NM + ".gds").top_level()[0]; by = {}
for p in c.get_polygons(): by.setdefault((p.layer, p.datatype), []).append(p.points)
(x0, y0), (x1, y1) = c.bounding_box(); fig, ax = plt.subplots(2, 1, figsize=(13, 9), gridspec_kw=dict(height_ratios=[1, 1.35]))
def draw(a, lws):
    for (k, col, lab, al), lw in zip((((11, 0), "#e8c46a", "electrodes and contacts", .9), ((1, 0), "#1f4fa8", "waveguides", 1), ((30, 0), "#c00000", "photodiodes", 1)), lws):
        a.add_collection(PolyCollection(by.get(k, []), facecolors=col, edgecolors=col, linewidths=lw, alpha=al)); a.plot([], [], color=col, lw=6, label=lab)
    a.set_aspect("equal"); a.set_xlabel("um"); a.set_ylabel("um")
draw(ax[0], (.1, .5, .3)); ax[0].set_xlim(x0, x1); ax[0].set_ylim(y0, y1); ax[0].set_title("8 x 8 cells, 16 modulators with 10.2 mm electrodes (virtual kit sp90v)")
YM_ = y1 / 4; ax[0].text(9000 - 2600 * IQ, YM_, "a: 8 row values", ha="center", va="center", bbox=dict(fc="white", ec="none", alpha=.9)); ax[0].text(9000 - 2600 * IQ, 3 * YM_, "b: 8 column values", ha="center", va="center", bbox=dict(fc="white", ec="none", alpha=.9))
pd = by[(30, 0)]; X = min(p[:, 0].min() for p in pd); Y = max(p[:, 1].max() for p in pd); draw(ax[1], (.1, 0, 0)); ax[1].set_xlim(X - (420 if IQ else 280), X + 200); ax[1].set_ylim(Y - (330 if IQ else 165), Y + 75)
ax[1].set_title("one cell: 1/8 taken from the row bus and from the column bus, " + ("4 x 4 coupler, two photodiode pairs (1, 4) and (2, 3)" if IQ else "2 x 2 coupler, photodiode pair")); ax[1].legend(loc="lower left", frameon=True); fig.tight_layout(); fig.savefig(O + "/" + NM + ".png", dpi=110)
