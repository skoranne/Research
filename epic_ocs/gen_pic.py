#!/usr/bin/env python3
"""Photonic chip of the protected projective-plane switch on the VIRTUAL kit sp90v (sp90v/tech.json).

    python3 gen_pic.py [OUTDIR]          # writes pic_ocs.gds, pic_ocs.json, pic_ocs.png, pic_zoom.png

Switch: PG(2,2), 7 ports, two planes (working D = {0,1,3}, protection 3 D = {0,2,3}): 14 hubs of 3 x 3,
a 1 x 6 selector at every port. Every element is a thermo-optic Mach-Zehnder cell with one heater and two pads.
One SiN layer; waveguides cross at 90 degrees in the three wiring channels.
The kit is invented (SkyWater publishes no SP90 rules); the layout is checked against these invented rules only.
"""
import json, math, os, sys
import gdstk

CHIP = globals().get("CHIP", False)          # set by gen_epic.py, which runs this file up to its write-out and adds the ports and the metal
EO = CHIP or "--eo" in sys.argv                      # thin-film lithium niobate push-pull cells instead of heaters
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OUT = ARGS[0] if ARGS else os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
NAME = "pic_ocs_eo" if EO else "pic_ocs"
TECH = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "sp90v", "tech.json")))
L = {k: tuple(v) for k, v in TECH["layers"].items()}
W = TECH["core"]["width_um"]; R = TECH["rules"]["WG.R.1"]["min_bend_radius_um"]
Q, N, D1 = 2, 7, [0, 1, 3]
D2 = sorted((3 * d) % N for d in D1)
PLANES = [D1, D2]
U = 45.0                      # terminal grid: left terminals of a channel on even multiples, right ones on odd
GAP, TP = 50.0, 25.0          # stage gap, trunk pitch
CPL = {"1x2": (5.75, 24.25, 1.5, 2.4), "2x2": (5.0, 74.25, 1.6, 2.0), "taper": 12.0}      # couplers designed in fdtd/: box width, length, guide offset, guide width at the box
_x = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fdtd", "crossing.json"); XSH = json.load(open(_x)) if os.path.exists(_x) else None
MMI1, MMI2 = CPL["1x2"][1], CPL["2x2"][1]; HEAD = 12.0; H0 = HEAD + MMI1 + 39.5 + 30.0              # H0: start of the electrodes
EOP = TECH["electro_optic"]
ARM = round(1e4 * EOP["v_pi_l_push_pull_V_cm"] / EOP["drive_V"] / 10) * 10.0 + 50.0 if EO else 300.0   # electrode length for pi at the drive voltage
LM = ARM + 260.0

cell = gdstk.Cell("pic_ocs")
stats = {"mzi": 0, "crossings": 0, "pads": 0, "min_radius": R, "wg_len_um": 0.0}
wires, cellbox, internal = [], [], [False]     # every waveguide outside a cell (corner points), every cell (x, y, s) in the order of the bits drv[]
segs = []                     # (x0, y0, x1, y1, net) straight axis-parallel channel segments, for the crossing count


def rect(layer, x0, y0, x1, y1):
    cell.add(gdstk.rectangle((min(x0, x1), min(y0, y1)), (max(x0, x1), max(y0, y1)), layer=layer[0], datatype=layer[1]))


def wg(points):
    """Manhattan waveguide with circular bends of the minimum radius; every leg must leave room for its bends."""
    pts = [points[0]] + [p for i, p in enumerate(points[1:], 1) if p != points[i - 1]]
    for i in range(len(pts) - 1):
        leg = abs(pts[i + 1][0] - pts[i][0]) + abs(pts[i + 1][1] - pts[i][1])
        need = (R if i > 0 else 0) + (R if i < len(pts) - 2 else 0)
        assert leg >= need - 1e-9, f"leg {pts[i]} -> {pts[i+1]} is {leg}, bends need {need}"
        stats["wg_len_um"] += leg
    if not internal[0]: wires.append(pts)
    if len(pts) == 2:
        cell.add(gdstk.FlexPath(pts, W, layer=L["WG"][0], datatype=L["WG"][1]))
    else:
        cell.add(gdstk.FlexPath(pts, W, bend_radius=R, tolerance=1e-3, layer=L["WG"][0], datatype=L["WG"][1]))


def coupler_box(kind, x, y, s, yin, yout):
    """Multimode coupler from x on (light along s) with its tapers, as drawn in the FDTD model fdtd/parts.jl."""
    wb, lb, _, wt = CPL[kind]; t = CPL["taper"]; rect(L["WG"], x, y - wb / 2, x + s * lb, y + wb / 2)
    for xb, d, ys in ((x, -s, yin), (x + s * lb, s, yout)):
        for v in ys: cell.add(gdstk.Polygon([(xb, y + v - wt / 2), (xb + d * t, y + v - W / 2), (xb + d * t, y + v + W / 2), (xb, y + v + wt / 2)], layer=L["WG"][0], datatype=L["WG"][1]))
    rect(L["COUPLER"], x - s * (36 if len(yin) > 1 else t), y - 24, x + s * (lb + 36), y + 24)      # up to where the guides have turned away: the marker cuts them at right angles


def crossing(x, y):
    """Marker and shape of a crossing: both guides widen over l on either side, width at 0, l/3, 2l/3 from fdtd/epic_cross2.jl (cubic through the four)."""
    l = XSH["l_um"] if XSH else 2.0; e = max(3.0, l + 1.0); rect(L["XING"], x - e, y - e, x + e, y + e); stats["crossings"] += 1
    if not XSH: return
    ws = XSH["w_um"] + [W]; sn_ = [0, 1 / 3, 2 / 3, 1]; prof = lambda t: sum(ws[i] * math.prod((t - sn_[j]) / (sn_[i] - sn_[j]) for j in range(4) if j != i) for i in range(4))
    u = [l * (k / 24 - 1) for k in range(49)]; hw = [prof(abs(v) / l) / 2 for v in u]; p = [(v, h) for v, h in zip(u, hw)] + [(v, -h) for v, h in zip(u[::-1], hw[::-1])]
    for f in (lambda a, b: (x + a, y + b), lambda a, b: (x + b, y + a)): cell.add(gdstk.Polygon([f(a, b) for a, b in p], layer=L["WG"][0], datatype=L["WG"][1]))


def mzi(x, y, s):
    """1 x 2 (s = +1, input at (x, y), outputs at x + s LM, y +- U) or 2 x 1 (s = -1) Mach-Zehnder cell. Returns the two far ports."""
    stats["mzi"] += 1; cellbox.append((x, y, s)); internal[0] = True
    X = lambda d: x + s * d
    a0 = HEAD + MMI1; a1 = a0 + 39.5; b0 = a1 + ARM; b1 = b0 + 50; c1 = b1 + MMI2; T = CPL["taper"]
    assert abs(c1 + 60 - LM) < 1e-9
    y1, w1, y2, w2 = CPL["1x2"][2], CPL["1x2"][3], CPL["2x2"][2], CPL["2x2"][3]
    coupler_box("1x2", X(HEAD), y, s, [0.0], [y1, -y1]); coupler_box("2x2", X(b1), y, s, [y2, -y2], [y2, -y2])
    for t in (+1, -1):
        wg([(X(a0 + T), y + y1 * t), (X(a0 + 34), y + y1 * t), (X(a0 + 34), y + U * t), (X(b0 + 16), y + U * t), (X(b0 + 16), y + y2 * t), (X(b1 - T), y + y2 * t)])
        wg([(X(c1 + T), y + y2 * t), (X(c1 + 34), y + y2 * t), (X(c1 + 34), y + U * t), (X(LM), y + U * t)])
    h0 = a1 + 30; h1 = b0 - 5
    if EO:                                                           # signal strip between the arms, ground strips outside: push-pull
        rect(L["LN"], X(h0 - 5), y - U - 80, X(h1 + 5), y + U + 80)
        rect(L["M1"], X(h0), y - U + 4.5, X(h1), y + U - 4.5)
        rect(L["M1"], X(h0), y + U + 4.5, X(h1), y + U + 75); rect(L["M1"], X(h0), y - U - 75, X(h1), y - U - 4.5)
        xm = (h0 + h1) / 2
        if not CHIP: rect(L["PAD"], X(xm - 30), y - 30, X(xm + 30), y + 30); rect(L["PAD"], X(xm - 30), y + U + 9, X(xm + 30), y + U + 69)
        stats["pads"] += 2
    else:                                                            # heater over the upper arm, a pad at each end
        rect(L["HTR"], X(h0), y + U - 1.5, X(h1), y + U + 1.5)
        for hx in (h0 + 37, h1 - 37):
            rect(L["M1"], X(hx - 5), y + U - 2.5, X(hx + 5), y + U + 20)
            rect(L["M1"], X(hx - 32), y + U + 15, X(hx + 32), y + U + 79); rect(L["PAD"], X(hx - 30), y + U + 17, X(hx + 30), y + U + 77)
            stats["pads"] += 1
    rect(L["DEVREC"], X(0), y - U - 3, X(LM), y + U + 80)
    internal[0] = False
    return (X(LM), y + U), (X(LM), y - U)


def tree(x, ys, s, xend):
    """Binary tree of cells over the leaves at heights ys (bottom to top), root port at (x, returned y); leaves end at xend."""
    def node_y(lo, hi):                                   # attach heights of the two children
        for y in (hi - U, lo + U, (lo + hi) / 2):
            if all(abs(d) < 1e-9 or abs(d) >= 2 * R + 5 - 1e-9 for d in (hi - (y + U), lo - (y - U))):
                return y
        raise ValueError((lo, hi))
    def plan(ls):                                         # -> (attach y, depth, structure)
        if len(ls) == 1:
            return ls[0], 0, None
        h = (len(ls) + 1) // 2
        lo = plan(ls[:h]); hi = plan(ls[h:])
        return node_y(lo[0], hi[0]), 1 + max(lo[1], hi[1]), (lo, hi)
    root = plan(list(ys))
    def draw(nd, xin):
        y, _, kids = nd
        if kids is None:
            if abs(xin - xend) > 1e-9: wg([(xin, y), (xend, y)])
            return
        up, dn = mzi(xin, y, s)
        for port, kid in ((up, kids[1]), (dn, kids[0])):
            xn = port[0] + s * GAP
            wg([port, (port[0] + s * GAP / 2, port[1]), (port[0] + s * GAP / 2, kid[0]), (xn, kid[0])])
            draw(kid, xn)
    draw(root, x)
    return root[0], root[1]


def tree_width(depth):
    return depth * LM + depth * GAP


def channel(x0, x1, links):
    """Links (yl, yr, net): stub at yl from x0, one trunk each, stub at yr to x1. Every stub / trunk meeting is a 90 degree crossing."""
    assert (x1 - x0) >= 2 * R + TP * (len(links) + 1) + 2 * R
    mine = []
    for i, (yl, yr, net) in enumerate(links):
        xt = x0 + 2 * R + TP * (i + 0.5)
        assert abs(yr - yl) >= 2 * R - 1e-9
        wg([(x0, yl), (xt, yl), (xt, yr), (x1, yr)])
        mine += [(x0, yl, xt, yl, net), (xt, min(yl, yr), xt, max(yl, yr), net), (xt, yr, x1, yr, net)]
    cross = {}
    for a in mine:
        for b in mine:
            if a[4] == b[4] or not (a[1] == a[3] and b[0] == b[2]):
                continue                                  # a horizontal, b vertical
            if a[0] - 1e-9 <= b[0] <= a[2] + 1e-9 and b[1] - 1e-9 <= a[1] <= b[3] + 1e-9:
                # the meeting must be clear of the bends of both wires
                assert min(abs(b[0] - a[0]), abs(a[2] - b[0])) >= R + 2 and min(abs(a[1] - b[1]), abs(b[3] - a[1])) >= R + 2, (a, b)
                crossing(b[0], a[1])
                cross[a[4]] = cross.get(a[4], 0) + 1; cross[b[4]] = cross.get(b[4], 0) + 1
    return cross


def facet(x, y, s):
    """Two-tip edge coupler: tips 0.14 um wide, 0.7 um apart, joined to the waveguide by a taper block (TIP marker)."""
    for t in (+0.35, -0.35):
        cell.add(gdstk.Polygon([(x, y + t - 0.07), (x + s * 100, y + t - 0.25), (x + s * 100, y + t + 0.25), (x, y + t + 0.07)], layer=L["WG"][0], datatype=L["WG"][1]))
    cell.add(gdstk.Polygon([(x + s * 100, y - 0.6), (x + s * 150, y - 0.5), (x + s * 150, y + 0.5), (x + s * 100, y + 0.6)], layer=L["WG"][0], datatype=L["WG"][1]))
    rect(L["TIP"], x, y - 3, x + s * 150, y + 3)
    return x + s * 150


# ---------------------------------------------------------------- placement
DS, DH = 3, 2                                   # depth of a 1 x 6 selector and of a 1 x 3 hub tree
hub_y0 = lambda p, h, r: ((p * N + h) * 3 + r) * 6 * U          # lowest leaf of demux tree r of hub (plane p, hub h): even grid
HUBS_H = 2 * N * 3 * 6 * U
sel_y0 = lambda a: HUBS_H / 2 - N * 14 * U / 2 - U + a * 14 * U      # six leaves at 2U pitch per port, one free row between ports
xA = 500.0 if CHIP else 200.0; xA1 = xA + tree_width(DS)
c1w = 4 * R + TP * (N * 6 + 1); xB = xA1 + c1w; xB1 = xB + tree_width(DH)
c2w = 4 * R + TP * 10; xC1 = xB1 + c2w + tree_width(DH); xC = xC1
xD1 = xC + c1w + tree_width(DS); DIE_W = xD1 + 200.0; DIE_H = HUBS_H + 400.0; Y0 = 200.0
round2 = lambda v: round(v, 3)

sel_root = {}; ch1 = []; ch3 = []; paths = {}
for a in range(N):                               # input selectors (west) and output selectors (east)
    ys = [Y0 + sel_y0(a) + 2 * U * l for l in range(6)]
    ry, _ = tree(xA, ys, +1, xA1)
    if not CHIP: wg([(facet(0.0, ry, +1), ry), (xA, ry)])
    yo = [y + U for y in ys]                    # odd grid on the output side
    ro, _ = tree(xD1, yo, -1, xD1 - tree_width(DS))
    if not CHIP: wg([(facet(DIE_W, ro, -1), ro), (xD1, ro)])
    sel_root[a] = (ry, ro)
hub_cross = {}
for p, D in enumerate(PLANES):
    for h in range(N):
        mesh = []
        for r in range(3):
            base = Y0 + hub_y0(p, h, r)
            ys = [base + 2 * U * c for c in range(3)]
            yin, _ = tree(xB, ys, +1, xB1)                                  # demux of hub input r
            a = (h + D[r]) % N
            ch1.append((Y0 + sel_y0(a) + 2 * U * (3 * p + r), yin, ("in", a, p, r)))
            ym = [y + U for y in ys]
            yout, _ = tree(xC1, ym, -1, xC1 - tree_width(DH))               # mux of hub output r
            b = (h + D[r]) % N
            ch3.append((yout, Y0 + sel_y0(b) + U + 2 * U * (3 * p + r), ("out", b, p, r)))
            for c in range(3):
                mesh.append((ys[c], Y0 + hub_y0(p, h, c) + U + 2 * U * r, ("mesh", p, h, r, c)))
        hub_cross.update(channel(xB1, xB1 + c2w, mesh))
x1 = channel(xA1, xB, ch1); x3 = channel(xC, xC + c1w, ch3)
if not CHIP: rect(L["FLOORPLAN"], 0, 0, DIE_W, DIE_H); cell.add(gdstk.Label("pic_ocs: PG(2,2) x 2 planes, VIRTUAL kit sp90v", (300, DIE_H - 100), layer=L["TEXT"][0], texttype=L["TEXT"][1]))

# crossings on every connection a -> b through each plane
worst = {}
for p, D in enumerate(PLANES):
    w = 0
    for a in range(N):
        for b in range(N):
            if a == b: continue
            for r1, d1 in enumerate(D):
                for r2, d2 in enumerate(D):
                    if d1 != d2 and (d1 - d2) % N == (a - b) % N:
                        h = (a - d1) % N
                        w = max(w, x1.get(("in", a, p, r1), 0) + hub_cross.get(("mesh", p, h, r1, r2), 0) + x3.get(("out", b, p, r2), 0))
    worst[p] = w
# ---------------------------------------------------------------- write-out
lib = gdstk.Library(unit=1e-6, precision=1e-9); lib.add(cell)
os.makedirs(OUT, exist_ok=True); lib.write_gds(os.path.join(OUT, NAME + ".gds"))
info = {"actuation": "thin-film lithium niobate, push-pull" if EO else "thermo-optic heater", "electrode_or_heater_length_um": ARM - 50 if EO else ARM - 35,
        "kit": TECH["name"], "kit_status": TECH["status"], "plane_q": Q, "ports": N, "planes": PLANES, "hubs": 2 * N, "mzi_cells": stats["mzi"], "heater_pads": stats["pads"],
        "waveguide_crossings": stats["crossings"], "worst_crossings_on_a_path": {"working": worst[0], "protection": worst[1]}, "stages_on_a_path": 2 * DS + 2 * DH,
        "die_um": [round2(DIE_W), round2(DIE_H)], "die_mm2": round2(DIE_W * DIE_H * 1e-6), "waveguide_length_mm": round2(stats["wg_len_um"] * 1e-3), "bend_radius_um": R}
json.dump(info, open(os.path.join(OUT, NAME + ".json"), "w"), indent=1)
print(json.dumps(info, indent=1))
