#!/usr/bin/env python3
"""Photonic mantissa multiplier of the optical TPU clone on the VIRTUAL kit sp90v:   python3 gen_optmul.py    -> out/optmul.gds, out/optmul.json, out/optmul.png

One BF16 mantissa product = four 4 x 4 bit products. Laser -> splitter tree -> four amplitude modulators (a high, a low, b high, b low; the b drive changes sign
in the second half of the clock) -> each split in two -> crossing channel -> four 2 x 2 couplers with a heater that sets 90 degrees -> eight photodiodes in balanced pairs.
16 of them (one per processing element) as a 4 x 4 array. Only local contacts are drawn: no wiring to a die, no converters.
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); CHIP = True; sys.argv = [sys.argv[0]]
SRC = open(os.path.join(HERE, "gen_pic.py")).read(); __file__ = os.path.join(HERE, "gen_pic.py"); exec(SRC[SRC.index("import json"):SRC.index("# ---------------------------------------------------------------- placement")])
lpd = TECH["photodiode"]["length_um"]; mask = cell; cell = gdstk.Cell("optical_mul8"); A0 = 12 + CPL["1x2"][1]
def split(x, y, du):
    coupler_box("1x2", x + 12, y, 1, [0.0], [1.5, -1.5])
    for t in (1, -1): wg([(x + A0 + 12, y + 1.5 * t), (x + A0 + 34, y + 1.5 * t), (x + A0 + 34, y + du * t), (x + A0 + 60, y + du * t)])
    return x + A0 + 60
wg([(0, 0), (30, 0)]); x1 = split(30, 0, 250.0); x2 = [split(x1, 250.0 * t, 125.0) for t in (1, -1)][0]; xo = 0; left = []
for k, y in enumerate((375.0, 125.0, -125.0, -375.0)):
    up, dn = mzi(x2, y, +1); cell.add(gdstk.Polygon([(dn[0], dn[1] - W / 2), (dn[0] + 30, dn[1] - 0.07), (dn[0] + 30, dn[1] + 0.07), (dn[0], dn[1] + W / 2)], layer=1, datatype=0)); rect(L["TIP"], dn[0], dn[1] - 3, dn[0] + 30, dn[1] + 3)
    wg([up, (up[0] + 40, up[1])]); xo = split(up[0] + 40, up[1], 60.0); left += [y + 105.0, y - 15.0]
yk = (375.0, 125.0, -125.0, -375.0); right = [420.0, 170.0, -80.0, -330.0, -170.0, 330.0, -420.0, 80.0]                      # aH -> 1, 2   aL -> 3, 4   bH -> 3, 1   bL -> 4, 2
xc = xo + 4 * R + TP * 9; channel(xo, xc, [(l, r, i) for i, (l, r) in enumerate(zip(left, right))])
for y in yk:
    xb = xc + 170 + 34
    for t in (1, -1): wg([(xc, y + U * t), (xb - 34, y + U * t), (xb - 34, y + 1.6 * t), (xb - 12, y + 1.6 * t)])
    rect(L["HTR"], xc + 10, y + U - 1.5, xc + 140, y + U + 1.5)
    for hx in (xc + 13, xc + 137): rect(L["M1"], hx - 5, y + U - 2.5, hx + 5, y + U + 40)
    coupler_box("2x2", xb, y, 1, [1.6, -1.6], [1.6, -1.6]); xe = xb + CPL["2x2"][1]
    for t in (1, -1):
        wg([(xe + 12, y + 1.6 * t), (xe + 34, y + 1.6 * t), (xe + 34, y + U * t), (xe + 60, y + U * t)]); xp = xe + 60; wg([(xp, y + U * t), (xp + lpd, y + U * t)]); rect(L["PD"], xp, y + U * t - 6, xp + lpd + 4, y + U * t + 6)
        for s in (1, -1): rect(L["M1"], xp + 40, y + U * t + s * 12, xp + 120, y + U * t + s * 34)
XW = xe + 60 + lpd + 60; HGT = 1060.0; one = cell; cell = gdstk.Cell("optical_mul8_array"); wx = 60.0
for i in range(4):
    for j in range(4): cell.add(gdstk.Reference(one, (j * XW + wx, HGT * (i + 0.5) + 60)))
DW, DH = 4 * XW + 2 * wx, 4 * HGT + 120; rect(L["FLOORPLAN"], 0, 0, DW, DH); lib = gdstk.Library(unit=1e-6, precision=1e-9); lib.add(cell, one); lib.write_gds(os.path.join(OUT, "optmul.gds"))
info = {"multiplier_um": [round(XW, 1), HGT], "multiplier_mm2": round(XW * HGT * 1e-6, 3), "array_mm2": round(DW * DH * 1e-6, 2), "per_multiplier": {"modulators": 4, "splitters": 7, "couplers_2x2": 4, "photodiodes": 8, "crossings": stats["crossings"]}}
json.dump(info, open(os.path.join(OUT, "optmul.json"), "w"), indent=1); print(json.dumps(info))
