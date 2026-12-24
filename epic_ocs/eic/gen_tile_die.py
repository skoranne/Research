#!/usr/bin/env python3
"""Dies of the EPIC chip that carry one optical port each, SKY130.

    python3 gen_tile_die.py FLOW_DIR TOP OUT.gds     compute tile: routed core TOP (JuliaXLS flow) + 10 V modulator stage + photodiode receiver
    python3 gen_tile_die.py - phy OUT.gds            host interface: the same two circuits without a core, 1.8 V tx_in and rx_out on pads

Frame: core, signal rings on met4, slot row, four met5 power rings (VSS VDD VMID VHV), pads at 80 um. Bottom side: modulator drive `mod` (hv_stage)
and photodiode `pdin` (pd_rx) with the reference current `iref` beside it; top side: supplies, clk, rst_n, err (tile) or tx_in, rx_out (host).
The routines that bring core pins out through the core's own wiring, the ring router and the rectangle checker are those of gen_driver_die.py.
No pad has ESD protection. Writes OUT.gds and OUT.json (pads, probes, result of the checker). PLANT=1: control, one bridge and one missing via.
"""
import json, math, os, re, sys
import gdstk
import numpy as np
FLOW, TOP, OUTF = sys.argv[1:4]; HERE = os.path.dirname(os.path.abspath(__file__)); CELLS = os.path.join(HERE, "..", "out"); PHY = TOP in ("phy", "phy4"); LANES = 4 if TOP in ("phy4", "tpu_tile") else 1; TILE4 = TOP == "tpu_tile"
SRC = open(os.path.join(HERE, "gen_driver_die.py")).read()
def part(m0, m1, **sub):                               # a piece of gen_driver_die.py between two markers, with substitutions
    t = SRC[SRC.index(m0):SRC.index(m1)]
    for k, v in sub.items():
        old, new = v; assert old in t, old; t = t.replace(old, new)
    return t
exec(part("LAY = {", "PITCH, NSIDE")); PITCH = 80.0
PINS = {'clk', 'rst_n', 'rx', 'tx', 'err'} if LANES == 1 else {'clk', 'rst_n', 'err', 'busy'} | {f"{n}[{k}]" for n, w in (("rx", 4), ("tx", 4), ("me", 3)) for k in range(w)}
PN = lambda n: n.replace("[", "").replace("]", "")                                                             # core pin rx[2] -> die signal rx2
shapes = []
if PHY:
    R_SLOT0 = 300.0 if LANES == 1 else 600.0; pins = {}; dx = dy = 0.0
    def add(layer, x0, y0, x1, y1, net, what="wire"): shapes.append((layer, round(min(x0, x1), 4), round(min(y0, y1), 4), round(max(x0, x1), 4), round(max(y0, y1), 4), net, what))
else:
    exec(part("deff = ", "# ---------------------------------------------------------------- slots", n=("assert len(pins) == 244", "assert set(pins) == PINS, pins")))
    R_SLOT0 = max(math.ceil((max(dx, dy) / 2 + 60 + 8 * max(len(pins), 6)) / 20) * 20.0 if TILE4 else math.ceil((max(dx, dy) / 2 + 110) / 20) * 20.0, 300.0 if LANES == 1 else 600.0)
R_SLOT1, R_PAD, HALF = R_SLOT0 + 150, R_SLOT0 + 220, R_SLOT0 + 300
RINGS = {"VSS": R_SLOT0 + 20, "VDD": R_SLOT0 + 50, "VMID": R_SLOT0 + 80, "VHV": R_SLOT0 + 110}
exec(part("def slot_xy", "slots = ["))
if LANES == 1:
    TOPPADS = {-4: "VSS", -3: "VDD", -2: "VMID", -1: "tx_in" if PHY else "clk", 0: "VHV" if PHY else "rst_n", 1: "rx_out" if PHY else "err", 2: "VDD" if PHY else "VHV", 3: "VSS", 4: "VDD"}
    BOTPADS = {-3: "VSS", -1: "mod", 1: "pdin", 2: "iref", 4: "VSS"}; STG, RCV = {-1: ("tx_in" if PHY else "tx", "mod")}, {1: ("rx_out" if PHY else "rx", "pdin", "iref")}
else:                                                                                     # four stages, four receivers with their reference beside them
    STG = {i: (f"{'tx_in' if PHY else 'tx'}{k}", f"mod{k}") for k, i in enumerate((-6, -5, -4, -3))}; RCV = {i: (f"{'rx_out' if PHY else 'rx'}{k}", f"pdin{k}", f"iref{k}") for k, i in enumerate((-1, 1, 3, 5))}
    TOPPADS = {-6: "VSS", -5: "VDD", -4: "VMID", 5: "VHV", 6: "VSS", 7: "VDD"}; TOPPADS.update({i: v[0] for i, v in STG.items()} | {-6: "tx_in0"} | {i: v[0] for i, v in RCV.items()} | {-7: "VSS", -2: "VMID", 0: "VHV", 2: "VDD", 4: "VDD", 6: "VSS", 7: "VDD"} if PHY else
                   {-3: "clk", -2: "rst_n", -1: "err", 0: "busy", 1: "me0", 2: "me1", 3: "me2", 4: "VDD"})
    if PHY: TOPPADS = dict(sorted(TOPPADS.items()))
    BOTPADS = {-7: "VSS", -2: "VSS", 7: "VSS"}; BOTPADS.update({i: v[1] for i, v in STG.items()} | {i: v[1] for i, v in RCV.items()} | {i + 1: v[2] for i, v in RCV.items()})
exec(part("def via4_array", "for net, r in RINGS.items():"))
drawn_pin = {}                                       # net -> slot pin that the die routing has to reach
if not PHY:
    exec(part("core_w = {", "wire_len = {}"))
    target = {n: ("T", i) for i, n in TOPPADS.items()} | {v[0]: ("B", i) for i, v in (STG | RCV).items()}
    r0 = max(dx, dy) / 2 + 30.0
    for j, nm in enumerate(sorted(pins)):
        P = pins[nm]; s, i = target[PN(nm)]; r = r0 + 8.0 * j; c = PITCH * i; tq, nq = ESC[nm]; xq, yq = tn2xy(P["side"], tq, nq)
        if P["side"] in "TB": sg = 1 if P["side"] == "T" else -1; add("met2", xq - 0.07, yq, xq + 0.07, sg * r, nm); pj = (xq, sg * r)
        else: sg = 1 if P["side"] == "R" else -1; add("met3", xq, yq - 0.15, sg * r, yq + 0.15, nm); pj = (sg * r, yq)
        junction(P["side"], *pj, nm); qj = slot_xy(s, c, r); qe = slot_xy(s, c, R_SLOT0 + 2.0)
        add("met2", c - 0.2, qj[1], c + 0.2, qe[1], nm); add("met2", c - 1.0, qe[1] - 1.0, c + 1.0, qe[1] + 1.0, nm, "slot pin"); junction(s, *qj, nm)
        for a, b in ring_path(r, pj, qj): add("met4", min(a[0], b[0]) - 0.3, min(a[1], b[1]) - 0.3, max(a[0], b[0]) + 0.3, max(a[1], b[1]) + 0.3, nm)
        drawn_pin[nm] = [P["x"], P["y"], "met2" if P["side"] in "TB" else "met3"]
def up_to_pad(net, c, y0):                           # met4 from the inner slot edge to the pad, under the power rings (top side)
    add("met4", c - 1.0, y0, c + 1.0, R_PAD + 6, net, "pad feed"); via4_array(c - 1.0, R_PAD - 5, c + 1.0, R_PAD + 5, net)
for i, net in TOPPADS.items():
    if not PHY and net not in RINGS:
        c, y = PITCH * i, R_SLOT0 + 2.0
        net = next(n for n in pins if PN(n) == net)
        for l in ("via2", "via3"): add(l, c - 0.1, y - 0.1, c + 0.1, y + 0.1, net, "via")
        add("met3", c - 0.5, y - 0.5, c + 0.5, y + 0.5, net, "slot pin"); up_to_pad(net, c, y - 0.5)
if PHY:
    for i, (net, *_) in (STG | RCV).items():    # straight through the empty middle to the slots of the bottom side
        c, y = PITCH * i, -(R_SLOT0 + 2.0); up_to_pad(net, c, y - 0.5); add("via3", c - 0.1, y - 0.1, c + 0.1, y + 0.1, net, "via"); add("met3", c - 0.5, y - 0.5, c + 0.5, y + 0.5, net, "slot pin")
# metal patches for faults of the core's router that the kit deck found (patches.json next to the core layout: layer, rectangle in core coordinates, net)
if not PHY and os.path.exists(os.path.join(FLOW, "patches.json")):
    for ly, x0, y0, x1, y1, net in json.load(open(os.path.join(FLOW, "patches.json"))): add(ly, x0 + OX, y0 + OY, x1 + OX, y1 + OY, net, "patch")
# ---------------------------------------------------------------- power
exec(part("for net, r in RINGS.items():", "for (s, i), net in sup.items():"))
sup = {("T", i): n for i, n in TOPPADS.items() if n in RINGS}; sup.update({("B", i): n for i, n in BOTPADS.items() if n in RINGS})
exec(part("for (s, i), net in sup.items():", "# core ground: met5 straps"))
if not PHY:
    _m5 = [[*p.bounding_box()[0], *p.bounding_box()[1]] for p in _core.get_polygons(layer=72, datatype=20)]; _m5 = [(a + OX, b + OY, c + OX, d + OY) for a, b, c, d in _m5]
    _ring = max(sh[4] for sh in shapes if sh[6] == "core power" and sh[0] == "met5" and sh[5] == "VSS"); _rbot = min(sh[2] for sh in shapes if sh[6] == "core power" and sh[0] == "met5" and sh[5] == "VSS")
    def strap_x(outside):                            # the core's router may run signals on met5 beyond its ground ring: a place for the 6 um strap 2 um clear of them
        for k in range(601):
            for x in (0.5 * k, -0.5 * k):
                if all(b[2] < x - 5 or b[0] > x + 5 for b in _m5 if outside(b)): return x
        raise RuntimeError("no place for the ground strap")
    XT, XB = strap_x(lambda b: b[3] > _ring + 0.01), strap_x(lambda b: b[1] < _rbot - 0.01)
    exec(part("# core ground: met5 straps", "# ---------------------------------------------------------------- pads, slots", a=("sg * 2640.0", "sg * (R_SLOT0 - 10)"), b=("sg * 2630.0", "sg * (R_SLOT0 - 20)"), c=("sg * 2636.0", "sg * (R_SLOT0 - 14)"), e=("add(\"met5\", -3, ytop - 2.0, 3,", "add(\"met5\", XT - 3, ytop - 2.0, XT + 3,"), f=("add(\"met5\", -3, -RINGS[\"VSS\"], 3,", "add(\"met5\", XB - 3, -RINGS[\"VSS\"], XB + 3,")))
# ---------------------------------------------------------------- pads, circuits, layout
die = gdstk.Cell("epic_die_" + (TOP if PHY else TOP.replace("epic_tile_", "").replace("_tile", ""))); lib = gdstk.Library(unit=1e-6, precision=1e-9)
if not PHY:
    lib = gdstk.read_oas(os.path.join(FLOW, TOP + ".oas")); core = [c for c in lib.cells if c.name == TOP][0]; die.add(gdstk.Reference(core, (OX, OY)))
lib.add(die); padmap = []; probes = []
for f, g in (("hv_stage", STG), ("pd_rx", RCV)):
    c = gdstk.read_gds(os.path.join(CELLS, f + ".gds")).cells[0]; lib.add(c)
    for i in g: die.add(gdstk.Reference(c, (PITCH * i, -R_SLOT0), x_reflection=True))
for side, pads in (("T", TOPPADS), ("B", BOTPADS)):
    for i, net in pads.items():
        px, py = slot_xy(side, PITCH * i, R_PAD); add("met5", px - 30, py - 30, px + 30, py + 30, next((n for n in pins if PN(n) == net), net), "pad"); padmap.append({"net": net, "x_um": px, "y_um": py})
        die.add(gdstk.rectangle((px - 27, py - 27), (px + 27, py + 27), layer=LAY["pad"][0], datatype=LAY["pad"][1]))
        die.add(gdstk.Label(net, (px, py), layer=LAY["met5"][0], texttype=5))
for i, (_, net, *_) in (STG | RCV).items():                                       # circuit output strip (v 146-150) to its pad
    add("met5", PITCH * i - 4, -(R_SLOT0 + 146.5), PITCH * i + 4, -R_PAD, net, "slot to pad")
for i, v in RCV.items():
    c = PITCH * i; add("met5", c + 30, -(R_SLOT0 + 137), c + PITCH + 6, -(R_SLOT0 + 132), v[2], "slot to pad"); add("met5", c + PITCH - 6, -(R_SLOT0 + 132), c + PITCH + 6, -R_PAD, v[2], "slot to pad")
B = -R_SLOT0                                                                    # probes: [x, y, layer] inside the circuits -> the net they must be on
for i, (q, o) in STG.items():
    c = PITCH * i
    for net, p in ((q, (c, B - 2, "met3")), (o, (c, B - 148, "met5")), ("VSS", (c - 27.5, B - 20, "met4")), ("VDD", (c - 22.5, B - 50, "met4")), ("VMID", (c + 21.5, B - 80, "met4")), ("VHV", (c + 26.5, B - 110, "met4"))): probes.append({"net": net, "at": list(p)})
for i, (q, o, f) in RCV.items():
    c = PITCH * i
    for net, p in ((q, (c, B - 2, "met3")), (o, (c, B - 148, "met5")), (f, (c + 18, B - 100, "met4")), ("VSS", (c - 27.5, B - 20, "met4")), ("VDD", (c - 22.5, B - 50, "met4"))): probes.append({"net": net, "at": list(p)})
die.add(gdstk.rectangle((-HALF, -HALF), (HALF, HALF), layer=LAY["boundary"][0], datatype=LAY["boundary"][1]))
for sh in shapes:
    if sh[6] not in ("core pin", "core power"): die.add(gdstk.rectangle((sh[1], sh[2]), (sh[3], sh[4]), layer=LAY[sh[0]][0], datatype=LAY[sh[0]][1]))
if os.environ.get("PLANT"):
    a = next(sh for sh in shapes if sh[6] == "pad feed"); add("met4", a[1], R_SLOT0 + 60, a[1] + 85, R_SLOT0 + 62, "planted"); shapes.remove(next(sh for sh in shapes if sh[0] == "via3"))
exec(part("arr = {}", "for nm in pins:", m=("for ly in MINW:", "for ly in [l for l in MINW if l in arr]:")))
if os.environ.get("PLANT"): print("PLANTED", viol); sys.exit(0)
lib.write_gds(OUTF)
info = {"die": die.name, "half_um": HALF, "core_um": [dx, dy], "pads": padmap, "probes": probes, "core_pins": {PN(n): v for n, v in drawn_pin.items()}, "violations": viol, "rectangles": len(shapes), "core_pin_exits": None if PHY else escapes}
json.dump(info, open(OUTF.replace(".gds", ".json"), "w"), indent=1); print(json.dumps({k: v for k, v in info.items() if k not in ("pads", "probes")}))
for e in examples: print("EXAMPLE", e)
