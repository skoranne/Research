#!/usr/bin/env python3
"""Summing optical multiplier (dot-product engine) on the VIRTUAL kit sp90v:   python3 gen_dot.py [N] [iq]    -> out/dotN.gds or out/dotNiq.gds, .json     (N = 8, 32)

Laser -> two halves (one with a 0 / 90 degree phase modulator) -> two splitter trees -> N + N signed amplitude modulators with 10.2 mm electrodes -> N row and
N column buses -> N x N cells: a side coupler takes 1/N of each bus, a 2 x 2 coupler interferes them, a photodiode pair collects the difference over the whole sum.
With iq a cell has a 4 x 4 coupler (fdtd/parts.jl M44) and two diode pairs, outputs (1, 4) and (2, 3): both phases in one pass, no 0 / 90 degree modulator.
Tap lengths from out/fdtd/tapscan.txt. Only local contacts are drawn: no pads, no integrator, no converters.
"""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); CHIP = True; NC = int(sys.argv[1]) if len(sys.argv) > 1 else 8; IQ = 'iq' in sys.argv; sys.argv = [sys.argv[0]]
SRC = open(os.path.join(HERE, "gen_pic.py")).read(); __file__ = os.path.join(HERE, "gen_pic.py"); exec(SRC[SRC.index("import json"):SRC.index("# ---------------------------------------------------------------- placement")])
NAME_ = "dot%d%s" % (NC, "iq" if IQ else ""); ARM = 10200.0; LM = ARM + 260.0; lpd = TECH["photodiode"]["length_um"]; cell = gdstk.Cell(NAME_); A0 = 12 + CPL["1x2"][1]; PY = 340.0 if IQ else 270.0; YI = 1.5275 if IQ else 1.6; H4 = (11.75, 193.0, 3.055, 2.4); WGL = (L["WG"][0], L["WG"][1])
tab = [list(map(float, l.split("\t"))) for l in open(os.path.join(HERE, "out", "fdtd", "tapscan.txt")).readlines()[1:]]
def taplen(f):                                                     # angle is linear in length: interpolate asin sqrt(tap)
    t = math.asin(math.sqrt(f)); p = [(r[0], math.asin(math.sqrt(r[5] / (r[5] + r[6])))) for r in tab]
    a, b = next(((a, b) for a, b in zip(p, p[1:]) if t <= b[1]), (p[-2], p[-1])); return round(a[0] + (b[0] - a[0]) * (t - a[1]) / (b[1] - a[1]), 2)
TAPS = [taplen(1 / (NC - k)) for k in range(NC - 1)]; TL = max(TAPS)
def hybrid(x, y):
    """4 x 4 coupler with its box from x on, centre y: inputs on guides 1 and 2, four diodes at y +- 50 and +- 130."""
    wb, lb, p, wt = H4; ys = [p * k for k in (1.5, 0.5, -0.5, -1.5)]; rect(L["WG"], x, y - wb / 2, x + lb, y + wb / 2)
    for xb, d, q in ((x, -1, ys[:2]), (x + lb, 1, ys)):
        for v in q: poly([(xb, y + v - wt / 2), (xb + d * 12, y + v - W / 2), (xb + d * 12, y + v + W / 2), (xb, y + v + wt / 2)])
    rect(L["COUPLER"], x - 36, y - 26, x + lb + 62, y + 26); return [(v, x + lb + (34 if k in (0, 3) else 58), (130.0, 50.0, -50.0, -130.0)[k]) for k, v in enumerate(ys)]
def split(x, y, du):
    coupler_box("1x2", x + 12, y, 1, [0.0], [1.5, -1.5])
    for t in (1, -1): wg([(x + A0 + 12, y + 1.5 * t), (x + A0 + 34, y + 1.5 * t), (x + A0 + 34, y + du * t), (x + A0 + 60, y + du * t)])
    return x + A0 + 60
def poly(p): cell.add(gdstk.Polygon(p, layer=WGL[0], datatype=WGL[1]))
def tap(x, y, Ls, m):
    """Side coupler of fdtd/dot_fdtd.jl: bus along u, tap on its right-hand side, ending in a quarter bend away from it. m maps (u along, v away from the bus)."""
    yt = 1.5; poly([m(0, yt - 0.075), m(8, yt - 0.5), m(8 + Ls, yt - 0.5), m(8 + Ls, yt + 0.5), m(8, yt + 0.5), m(0, yt + 0.075)])
    arc = lambda r: [(8 + Ls + r * math.sin(q), yt + 20 - r * math.cos(q)) for q in [math.pi / 2 * i / 64 for i in range(65)]]
    poly([m(*p) for p in arc(19.5) + arc(20.5)[::-1]]); p, q = m(-1, -1), m(8 + Ls + 21, 22); rect(L["COUPLER"], *p, *q)
XA = 16 + 28 + TL; YM = -168.0 if IQ else -(16 + 28 + TL) - 6; XB = XA + 32; XE = XB + (H4[1] + 24 if IQ else CPL["2x2"][1]); PX = math.ceil((XE + 60 + lpd + 40) / 10) * 10.0
# feed: root split, phase modulator, trees, modulators
HG = NC * PY; yb, ya = HG, 0.0; mid = HG / 2; yc = mid
wg([(0, yc), (60, yc)]); x = split(60, yc, HG / 2); xq = x + (60 if IQ else 2700)
wg([(x, yb), (xq, yb)]); wg([(x, ya), (xq, ya)]); IQ or [rect(*q) for q in ((L["LN"], x + 60, ya - 90, x + 2660, ya + 90), (L["M1"], x + 70, ya + 4.5, x + 2650, ya + 34.5), (L["M1"], x + 70, ya - 34.5, x + 2650, ya - 4.5))]
ends = {ya: [ya], yb: [yb]}; x = xq
for d in range(int(math.log2(NC))):
    du = HG / 2 ** (d + 2)
    for k in ends: ends[k] = [y + t * du for y in ends[k] for t in (-1, 1)]; [xn := split(x, y, du) for y in sorted({(ends[k][2 * i] + ends[k][2 * i + 1]) / 2 for i in range(len(ends[k]) // 2)})]
    x = xn
port = {}
for k in ends:
    for i, y in enumerate(sorted(ends[k])):
        up, dn = mzi(x, y, +1); poly([(dn[0], dn[1] - W / 2), (dn[0] + 30, dn[1] - 0.07), (dn[0] + 30, dn[1] + 0.07), (dn[0], dn[1] + W / 2)]); rect(L["TIP"], dn[0], dn[1] - 3, dn[0] + 30, dn[1] + 3); port[k, i] = up
X0 = x + LM + 60; rows = [port[ya, NC - 1 - r][1] for r in range(NC)]                            # row 0 on top
for r, y in enumerate(rows): wg([(x + LM, y), (X0 + (NC - 1) * PX + XA, y), (X0 + (NC - 1) * PX + XA, y + YM + YI), (X0 + (NC - 1) * PX + XB - 12, y + YM + YI)])
for c in range(NC): p = port[yb, c]; xb = X0 + c * PX; wg([p, (xb, p[1]), (xb, rows[-1] + YM - YI), (xb + XB - 12, rows[-1] + YM - YI)])
for r, y in enumerate(rows):
    for c in range(NC):
        xo, yo = X0 + c * PX, y + YM; crossing(xo, y)
        if c < NC - 1:
            u0 = XA - 28 - TAPS[c]; tap(0, 0, TAPS[c], lambda u, v: (xo + u0 + u, y - v)); wg([(xo + XA, y - 21.5), (xo + XA, yo + YI), (xo + XB - 12, yo + YI)])
        if r < NC - 1:
            v0 = -YM + YI - 28 - TAPS[r]; tap(0, 0, TAPS[r], lambda u, v: (xo + v, y - v0 - u)); wg([(xo + 21.5, yo - YI), (xo + XB - 12, yo - YI)])
        if IQ:
            for v, xv, yv in hybrid(xo + XB, yo - 3.055):
                y0_ = yo - 3.055; xp = xo + XE + 60; wg([(xo + XB + H4[1] + 12, y0_ + v), (xv, y0_ + v), (xv, y0_ + yv), (xp + lpd, y0_ + yv)]); rect(L["PD"], xp, y0_ + yv - 6, xp + lpd + 4, y0_ + yv + 6)
                for s in (1, -1): rect(L["M1"], xp + 5, y0_ + yv + s * 12, xp + lpd - 5, y0_ + yv + s * 34)
            continue
        coupler_box("2x2", xo + XB, yo, 1, [1.6, -1.6], [1.6, -1.6])
        for t in (1, -1):
            wg([(xo + XE + 12, yo + 1.6 * t), (xo + XE + 34, yo + 1.6 * t), (xo + XE + 34, yo + U * t), (xo + XE + 60 + lpd, yo + U * t)]); xp = xo + XE + 60; rect(L["PD"], xp, yo + U * t - 6, xp + lpd + 4, yo + U * t + 6)
            for s in (1, -1): rect(L["M1"], xp + 5, yo + U * t + s * 12, xp + lpd - 5, yo + U * t + s * 34)
lo, hi = cell.bounding_box(); M = 80.0; dw, dh = hi[0] - lo[0] + M, hi[1] - lo[1] + 2 * M; rect(L["FLOORPLAN"], 0, lo[1] - M, hi[0] + M, hi[1] + M); rect(L["TIP"], 0, yc - 3, 55, yc + 3)
lib = gdstk.Library(unit=1e-6, precision=1e-9); lib.add(cell); lib.write_gds(os.path.join(OUT, NAME_ + ".gds"))
info = {"cells": NC, "die_mm": [round((hi[0] + M) / 1000, 2), round(dh / 1000, 2)], "cell_um": [PX, PY], "tap_um": TAPS, "electrode_mm": ARM / 1000, "modulators": stats["mzi"], "crossings": stats["crossings"], "photodiodes": (4 if IQ else 2) * NC * NC}
json.dump(info, open(os.path.join(OUT, NAME_ + ".json"), "w"), indent=1); print(json.dumps(info))
