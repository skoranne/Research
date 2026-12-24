#!/usr/bin/env python3
"""Labelled pictures of the EPIC chip (out/epic_chip.png, out/epic_port.png). Python because the layout is read with gdstk, like its generators."""
import json, os, sys
import gdstk, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
N = sys.argv[1] if len(sys.argv) > 1 else "epic"; O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"); ch = json.load(open(O + f"/{N}_chip.json")); c = gdstk.read_gds(O + f"/{N}_pic.gds").cells[0]; by = {}
for p in c.get_polygons(): by.setdefault((p.layer, p.datatype), []).append(p.points)
LAY = [((11, 0), "#e8c46a", "electrodes (metal 1)", .9), ((13, 0), "#7fbf9a", "metal 2", .7), ((14, 0), "#d98c8c", "metal 3, bumps", .7), ((1, 0), "#1f4fa8", "waveguides", 1), ((30, 0), "#c00000", "photodiodes", 1)]
NAME = {"driver": "driver die\n238 x 10 V", "host": "host\nPHY", "kaporin0": "KAPORIN 0", "kaporin1": "KAPORIN 1", "gdn0": "GDN_HLS 0", "gdn1": "GDN_HLS 1", **{f"tpu{k}": f"TPU tile {k}" for k in range(4)}}
def draw(f, box, size, lw, title):
    fig, ax = plt.subplots(figsize=size)
    for k, col, lab, al in LAY: ax.add_collection(PolyCollection(by.get(k, []), facecolors=col, edgecolors=col, linewidths=lw if k[0] == 1 else 0.1, alpha=al)); ax.plot([], [], color=col, lw=5, label=lab)
    for d in ch["dies"]:
        (x, y), h = d["at"], d["half"]; ax.add_patch(plt.Rectangle((x - h, y - h), 2 * h, 2 * h, fc="#6b4fa0", alpha=.25, ec="#3b2470", lw=1.6))
        if box[0] < x < box[1] and box[2] < y < box[3]: ax.text(x, y, NAME[d["name"]], ha="center", va="center", fontsize=12, weight="bold", color="#24104f", bbox=dict(fc="white", ec="none", alpha=.8, pad=2))
    W, H = ch["die_um"]; ax.add_patch(plt.Rectangle((0, 0), W, H, fc="none", ec="k", lw=1.2)); ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3]); ax.set_aspect("equal"); ax.axis("off"); ax.set_title(title, fontsize=13)
    ax.legend(loc="upper center", bbox_to_anchor=(.5, 0), ncol=5, frameon=False, fontsize=11); fig.savefig(O + "/" + f, dpi=130, bbox_inches="tight"); plt.close(fig)
W, H = ch["die_um"]; draw(N + "_chip.png", (-150, W + 150, -150, H + 150), (20, 10.6), .5, f"{'EPIC' if N == 'epic' else 'TPU'} chip, {W/1e3:.1f} x {H/1e3:.1f} mm, seen from above (dies face down); photonic process is a virtual kit")
x, y = next(d["at"] for d in ch["dies"] if d["name"] in ("kaporin0", "tpu0")); draw(N + "_port.png", (x - 1800, x + 2700, y - 1750, y + 1250) if N == "epic" else (x - 3400, x + 1400, y - 2700, y + 1300), (14, 9.5), .8, f"One port: {NAME['kaporin0' if N == 'epic' else 'tpu0']} die, its light modulators and photodiodes")
