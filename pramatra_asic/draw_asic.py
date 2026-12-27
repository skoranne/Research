#!/usr/bin/env python3
"""Render publication-quality full-die and zoomed multi-panel PNG figures directly from PRAMATRA ASIC GDSII.

Usage: python3 draw_asic.py out/pramatra_4x4_sin810 out/pramatra_asic_layout.png
"""
import json, sys
import gdstk
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

STYLES = {
    (99, 0): ("#f8fafc", "#334155", 1.0, 0.4, 1),   # DIE
    (68, 0): ("#e0f2fe", "#0284c7", 0.5, 0.14, 2),  # DEVREC
    (20, 0): ("#fef3c7", "#d97706", 0.6, 0.35, 3),  # EO LN/BTO window
    (18, 0): ("#e2e8f0", "#64748b", 0.4, 0.5, 4),   # Thermal trench
    (1, 0):  ("#1d4ed8", "#1d4ed8", 0.7, 0.95, 6),  # WG SiN/SOI core
    (1, 20): ("#93c5fd", "#2563eb", 0.4, 0.20, 5),  # Coupler marker
    (1, 30): ("#a7f3d0", "#059669", 0.5, 0.40, 5),  # 90-deg crossing
    (5, 0):  ("#b45309", "#78350f", 0.8, 0.95, 7),  # Sinai Cu mirror wall
    (10, 0): ("#dc2626", "#991b1b", 0.7, 0.90, 8),  # TiN Heater
    (30, 0): ("#7c3aed", "#5b21b6", 0.8, 0.85, 8),  # Photodiode
    (11, 0): ("#0f766e", "#115e59", 0.4, 0.55, 9),  # M1
    (13, 0): ("#0ea5e9", "#0369a1", 0.4, 0.48, 10), # M2
    (14, 0): ("#f59e0b", "#b45309", 0.8, 0.90, 11), # Bond pads
}


def draw_region(ax, polys_by_layer, xlim, ylim, title, pad_labels=False):
    x0, x1 = xlim
    y0, y1 = ylim
    for ly, (fc, ec, lw, alpha, z) in sorted(STYLES.items(), key=lambda kv: kv[1][4]):
        ps = polys_by_layer.get(ly, [])
        verts = []
        for p in ps:
            (px0, py0), (px1, py1) = p.bounding_box()
            if px1 >= x0 and px0 <= x1 and py1 >= y0 and py0 <= y1:
                verts.append(p.points)
        if verts:
            coll = PolyCollection(verts, facecolors=fc, edgecolors=ec, linewidths=lw, alpha=alpha, zorder=z)
            ax.add_collection(coll)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=9.5, loc="left", fontweight="bold", color="#1e293b")
    ax.set_xlabel("x (µm)", fontsize=8)
    ax.set_ylabel("y (µm)", fontsize=8)
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.15)


def main():
    prefix = sys.argv[1]
    out_png = sys.argv[2]
    J = json.load(open(prefix + ".json"))
    lib = gdstk.read_gds(prefix + ".gds")
    top = lib.top_level()[0]
    P = {}
    for p in top.get_polygons():
        P.setdefault((p.layer, p.datatype), []).append(p)

    fig = plt.figure(figsize=(14.5, 9.6), dpi=160)
    gs = fig.add_gridspec(2, 3, width_ratios=[1.55, 1.0, 1.0], wspace=0.25, hspace=0.28)
    ax_full = fig.add_subplot(gs[:, 0])
    draw_region(ax_full, P, (-80, 5080), (-80, 5080),
                f"(a) 5.0 × 5.0 mm PRAMATRA v2 ASIC ({J['wavelength_nm']} nm, {J['pads']} pads)")
    # Annotate architectural zones on full die
    for x, y, txt in [
        (860, 3760, "Zone A\n4-Stage PG-OCS\n(32 WINC MZI)"),
        (2580, 3760, "Zone B\n4x4 Core + Grice 75%\n+ SiN Delays"),
        (4150, 3760, "Zone C\n8 Fast EO\nRead Tiles"),
        (860, 1020, "Zone D: Sinai QRNG"),
        (3100, 1020, "Zone E: PCM Test Couplers"),
    ]:
        ax_full.text(x, y, txt, ha="center", va="bottom", fontsize=7.5, fontweight="bold",
                     color="#0f172a", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#94a3b8", alpha=0.88), zorder=20)

    ax_z1 = fig.add_subplot(gs[0, 1])
    draw_region(ax_z1, P, (1810, 2170), (1320, 1520), "(b) Passive Path-Matched Link Tile")

    ax_z2 = fig.add_subplot(gs[0, 2])
    draw_region(ax_z2, P, (2480, 2860), (1440, 1900), "(c) Grice 8-Mode 75% Boosted Tile")

    ax_z3 = fig.add_subplot(gs[1, 1])
    draw_region(ax_z3, P, (690, 920), (660, 820), "(d) Sinai Billiard QRNG (a=30 µm)")

    ax_z4 = fig.add_subplot(gs[1, 2])
    draw_region(ax_z4, P, (230, 620), (1200, 1580), "(e) PG-OCS MZI + Trenches + 90° XING")

    fig.savefig(out_png, bbox_inches="tight")
    print(f"Wrote {out_png}")


if __name__ == "__main__":
    main()
