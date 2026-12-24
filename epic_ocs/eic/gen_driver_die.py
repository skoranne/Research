#!/usr/bin/env python3
"""Driver die of the protected projective-plane switch on SKY130: floorplan, pads, power rings and top-level routing.

    python3 gen_driver_die.py FLOW_DIR [OUTDIR]      # FLOW_DIR: output of run_driver_core.jl flow

In the middle: the routed control core (ocs_driver_core, standard cells, from the JuliaXLS flow). Around it 260 pads
at 80 um: 238 cell outputs, 6 control, 16 supply. Every signal pad has a slot of 70 x 150 um behind it for its
circuit (10 V output stage hv_driver.spice with protection, or a 1.8 V buffer).
The 238 output slots hold the transistor-level stage hv_stage.gds (gen_hv_stage.py, run it first); the 6 control slots are
reserved area, and pad protection is not drawn.
Drawn and checked: the 244 wires from the core pins to the slots, the power rings and their connections.

Routing: every net has a square ring of its own size around the core on met4, large enough to pass in front of its
slot; from the core pin a straight wire to the ring, from the ring a straight wire to the slot (met2 where it runs vertically, met3 where horizontally). Rings of
different radius never meet, wires on met2 and met3 cross freely, and the three slots facing the core on each side
are supply pads, so a pin wire and a slot wire never share a track.
"""
import json, math, os, re, sys
import gdstk
import numpy as np

FLOW = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "out")
HERE = os.path.dirname(os.path.abspath(__file__))
TOP = "ocs_driver_core"
LAY = {"met2": (69, 20), "via2": (69, 44), "met3": (70, 20), "via3": (70, 44), "met4": (71, 20), "via4": (71, 44), "met5": (72, 20),
       "pad": (76, 20), "boundary": (235, 4), "slot": (236, 0), "text": (83, 44)}
MINW = {"met2": 0.14, "met3": 0.30, "met4": 0.30, "met5": 1.60}          # SKY130 minimum width and spacing of the layers used
MINS = {"met2": 0.14, "met3": 0.30, "met4": 0.30, "met5": 1.60}
PITCH, NSIDE = 80.0, 65                      # pad pitch, pads per side
R_SLOT0, R_SLOT1, R_PAD, HALF = 2650.0, 2800.0, 2870.0, 2950.0
RINGS = {"VSS": 2670.0, "VDD": 2700.0, "VMID": 2730.0, "VHV": 2760.0}    # centre radius of the power rings, 20 um wide
R0, RSTEP = 150.0, 2.0                       # signal rings

# ---------------------------------------------------------------- the core
deff = os.path.join(FLOW, TOP + "_filled.def"); txt = open(deff).read()
dbu = float(re.search(r"UNITS DISTANCE MICRONS (\d+)", txt).group(1))
dx, dy = [float(v) / dbu for v in re.search(r"DIEAREA \( 0 0 \) \( (\d+) (\d+) \)", txt).groups()]
OX, OY = -dx / 2, -dy / 2                    # core centre at the origin
shapes = []                                  # (layer, x0, y0, x1, y1, net, what)
def add(layer, x0, y0, x1, y1, net, what="wire"):
    shapes.append((layer, round(min(x0, x1), 4), round(min(y0, y1), 4), round(max(x0, x1), 4), round(max(y0, y1), 4), net, what))
pins = {}
for m in re.finditer(r"- (\S+) \+ NET \S+ \+ DIRECTION (\w+) \+ USE SIGNAL \+ LAYER (met\d) \( (-?\d+) (-?\d+) \) \( (-?\d+) (-?\d+) \) \+ PLACED \( (\d+) (\d+) \)", txt):
    nm, dr, ly = m.group(1), m.group(2), m.group(3); a = [float(v) / dbu for v in m.groups()[3:]]
    x, y = a[4] + OX, a[5] + OY
    side = "T" if y > -OY - 3 else "B" if y < OY + 3 else "L" if x < 0 else "R"
    assert (ly == "met2") == (side in "TB"), (nm, ly, side)
    pins[nm] = {"dir": dr, "side": side, "x": x, "y": y}
    add(ly, x + a[0], y + a[1], x + a[2], y + a[3], nm, "core pin")
assert len(pins) == 244
core_pg = {}
for net in ("VDD", "VSS"):
    blk = re.search(r"- %s \(.*?\n(.*?);" % net, txt[txt.index("SPECIALNETS"):], re.S).group(1)
    for m in re.finditer(r"RECT (met[45]) \( (\d+) (\d+) \) \( (\d+) (\d+) \)", blk):
        a = [float(v) / dbu for v in m.groups()[1:]]
        add(m.group(1), a[0] + OX, a[1] + OY, a[2] + OX, a[3] + OY, net, "core power")

# ---------------------------------------------------------------- slots and their signals
def slot_xy(side, c, r):
    return {"T": (c, r), "B": (c, -r), "R": (r, c), "L": (-r, c)}[side]
slots = [(s, i) for s in "TRBL" for i in range(-(NSIDE // 2), NSIDE // 2 + 1)]
sup = {}
for s in "TRBL":
    sup[(s, -1)] = "VHV"; sup[(s, 1)] = "VMID"; sup[(s, 0)] = "VSS" if s in "TB" else "VDD"
ang = lambda x, y: math.atan2(y, x) % (2 * math.pi)
free = sorted((sl for sl in slots if sl not in sup), key=lambda sl: ang(*slot_xy(sl[0], PITCH * sl[1], R_SLOT0)))
for j, net in zip((0, 62, 124, 186), ("VSS", "VHV", "VSS", "VHV")):          # 248 free slots, 244 signals: four more supply pads
    sup[free[j]] = net
free = [sl for sl in free if sl not in sup]
pl = sorted(pins, key=lambda nm: ang(pins[nm]["x"], pins[nm]["y"]))
def cost(off):
    t = 0.0
    for j, nm in enumerate(pl):
        sl = free[(j + off) % len(free)]; d = abs(ang(pins[nm]["x"], pins[nm]["y"]) - ang(*slot_xy(sl[0], PITCH * sl[1], R_SLOT0)))
        t += min(d, 2 * math.pi - d)
    return t
off = min(range(len(free)), key=cost)
assign = {nm: free[(j + off) % len(free)] for j, nm in enumerate(pl)}
radii = []; used = {}                           # a ring must reach its slot: half-size = |slot coordinate| + 10 + 2 k, k counting the slots at that distance
for nm in pl:
    c = abs(PITCH * assign[nm][1]); k = used.get(c, 0); used[c] = k + 1; radii.append(c + 10.0 + RSTEP * k)
assert len(set(radii)) == len(radii) and min(radii) >= R0 and max(radii) < R_SLOT0 - 40

# ---------------------------------------------------------------- signal routing
# The core's router also runs signal wires in the strip between the pins and the core boundary, so a wire that leaves a pin
# straight outward on the pin's layer can cross another net there. own[net] holds each net's core wiring (from the DEF), REAL the
# core's real metal rectangles, core_w what this script draws near the core. escape() leaves a pin straight if that corridor is free; otherwise it taps the net's own core wire
# within 8 um of the boundary, goes up to met4, leaves the core on met4 and comes back down to the pin's layer outside.
core_w = {"met2": [], "met3": [], "met4": []}; own = {}
PADS = {"M1M2": {"met2": 0.16}, "M2M3": {"met2": 0.185, "met3": 0.165}, "M3M4": {"met3": 0.19, "met4": 0.165}, "M4M5": {"met4": 0.59}}   # half-size of the router's via pads
for blk in re.split(r"\n\s*- ", txt[txt.index("\nNETS "):txt.index("END NETS")])[1:]:
    net = blk.split()[0]; o = own.setdefault(net, [])
    for m in re.finditer(r"(met[1234]) \( (-?\d+) (-?\d+) \) (?:\( (-?\d+|\*) (-?\d+|\*) \)|(\w+))", blk):
        ly = m.group(1); x1, y1 = float(m.group(2)) / dbu + OX, float(m.group(3)) / dbu + OY
        if m.group(6) == "RECT":                                                  # a patch: rectangle given relative to the point
            q = re.match(r" \( (-?\d+) (-?\d+) (-?\d+) (-?\d+) \)", blk[m.end():]); a = [float(v) / dbu for v in q.groups()]
            if ly in core_w: o.append((ly, x1 + a[0], y1 + a[1], x1 + a[2], y1 + a[3], "pad"))
            continue
        if m.group(6):
            assert m.group(6)[:4] in PADS or m.group(6).startswith("L1M1"), m.group(6)
            for l2, h in PADS.get(m.group(6)[:4], {}).items(): o.append((l2, x1 - h, y1 - h, x1 + h, y1 + h, "pad"))
            if m.group(6)[:4] in ("M2M3", "M3M4"): o.append(("via2" if m.group(6)[:4] == "M2M3" else "via3", x1 - 0.1, y1 - 0.1, x1 + 0.1, y1 + 0.1, "via"))
            continue
        if ly not in core_w: continue
        x2 = x1 if m.group(4) == "*" else float(m.group(4)) / dbu + OX; y2 = y1 if m.group(5) == "*" else float(m.group(5)) / dbu + OY
        hw = 0.07 if ly == "met2" else 0.15
        o.append((ly, min(x1, x2), min(y1, y2), max(x1, x2), max(y1, y2), "seg"))
_core = [c for c in gdstk.read_oas(os.path.join(FLOW, TOP + ".oas")).cells if c.name == TOP][0]      # the core's real metal (all rectangles)
REAL = {ly: np.array([[*p.bounding_box()[0], *p.bounding_box()[1]] for p in _core.get_polygons(layer=LAY[ly][0], datatype=20)]) + np.array([OX, OY, OX, OY])
        for ly in core_w}
REALV = {ly: np.array([[*p.bounding_box()[0], *p.bounding_box()[1]] for p in _core.get_polygons(layer=LAY[ly][0], datatype=44)]) + np.array([OX, OY, OX, OY])
         for ly in ("via2", "via3")}
def cut_free(ly, x0, y0, x1, y1):
    """No via cut of the core within the cut spacing (0.2 um) of a new cut."""
    Q = REALV[ly]; x0, x1 = min(x0, x1), max(x0, x1); y0, y1 = min(y0, y1), max(y0, y1); sp = 0.2 - 1e-6
    return not np.any((Q[:, 0] < x1 + sp) & (x0 < Q[:, 2] + sp) & (Q[:, 1] < y1 + sp) & (y0 < Q[:, 3] + sp))
OWNBOX = {}
for net, o in own.items():
    OWNBOX[net] = [(l, x0 - h, y0 - h, x1 + h, y1 + h) for (l, x0, y0, x1, y1, kind) in o if l in core_w
                   for h in [{"met2": 0.07, "met3": 0.15, "met4": 0.15}[l] if kind == "seg" else 0.0]]
for sh in shapes:
    if sh[6] == "core pin": OWNBOX.setdefault(sh[5], []).append((sh[0], *sh[1:5]))
def core_free(ly, x0, y0, x1, y1, net):
    """May a rectangle of net be drawn here? No other net's metal within the spacing (the core's real shapes, and what this script
    has drawn), and metal of the same net within the spacing must touch the rectangle or have the gap to it filled (else a notch)."""
    sp = MINS[ly] - 1e-6; x0, x1 = min(x0, x1), max(x0, x1); y0, y1 = min(y0, y1), max(y0, y1)
    if any(w[4] != net and w[0] < x1 + sp and x0 < w[2] + sp and w[1] < y1 + sp and y0 < w[3] + sp for w in core_w[ly]): return False
    Q = REAL[ly]
    for k in np.nonzero((Q[:, 0] < x1 + sp) & (x0 < Q[:, 2] + sp) & (Q[:, 1] < y1 + sp) & (y0 < Q[:, 3] + sp))[0]:
        q = Q[k]; cx, cy = (q[0] + q[2]) / 2, (q[1] + q[3]) / 2
        if not any(o[0] == ly and o[1] - 1e-6 <= cx <= o[3] + 1e-6 and o[2] - 1e-6 <= cy <= o[4] + 1e-6 for o in OWNBOX.get(net, [])): return False
        gx, gy = max(q[0] - x1, x0 - q[2]), max(q[1] - y1, y0 - q[3])
        if gx > 1e-6 or gy > 1e-6:                                            # apart: fine only if the gap between them is filled by metal
            G = (min(x1, q[2]) if gx > 1e-6 else max(x0, q[0]), min(y1, q[3]) if gy > 1e-6 else max(y0, q[1]),
                 max(x0, q[0]) if gx > 1e-6 else min(x1, q[2]), max(y0, q[1]) if gy > 1e-6 else min(y1, q[3]))
            if not np.any((Q[:, 0] <= G[0] + 1e-6) & (Q[:, 1] <= G[1] + 1e-6) & (Q[:, 2] >= G[2] - 1e-6) & (Q[:, 3] >= G[3] - 1e-6)): return False
    return True
EX, EY, OUTN = -OX, -OY, 1.5
def tn2xy(s, t, n): return {"T": (t, EY + n), "B": (t, -EY - n), "R": (EX + n, t), "L": (-EX - n, t)}[s]      # t along the edge, n outward from the boundary
def xy2tn(s, x, y): return {"T": (x, y - EY), "B": (x, -y - EY), "R": (y, x - EX), "L": (y, -x - EX)}[s]
def r5(v): return round(round(v / 0.005) * 0.005, 3)
escapes = {"straight": 0, "met4 from own wire": 0}; used_t = {k: [] for k in "TBLR"}; straight = set()
for nm, P in pins.items():                                                    # pass 1: the pins that can leave straight
    s = P["side"]; ly, hw = ("met2", 0.07) if s in "TB" else ("met3", 0.15); t0, n0 = xy2tn(s, P["x"], P["y"])
    a = tn2xy(s, t0 - hw, n0); b = tn2xy(s, t0 + hw, OUTN + 3.0)
    if core_free(ly, *a, *b, nm): straight.add(nm); used_t[s].append(t0); P["corridor"] = (ly, *a, *b)
for nm in straight: c = pins[nm]["corridor"]; core_w[c[0]].append((min(c[1], c[3]), min(c[2], c[4]), max(c[1], c[3]), max(c[2], c[4]), nm))
def escape(nm):
    """Bring net nm out of the core. Returns (t, n): the wire to the ring starts there on the pin's layer."""
    P = pins[nm]; s = P["side"]; pin_ly, hw = ("met2", 0.07) if s in "TB" else ("met3", 0.15); t0, n0 = xy2tn(s, P["x"], P["y"])
    if nm in straight: escapes["straight"] += 1; return t0, n0
    cands = []
    for (ly, x0, y0, x1, y1, kind) in own[nm]:                                # points on the net's own core wires near the boundary
        if kind != "seg": continue
        a = xy2tn(s, x0, y0); b = xy2tn(s, x1, y1); L = abs(a[0] - b[0]) + abs(a[1] - b[1])
        if ly == "met3" and L < 0.8: continue
        k = int(L / 0.23)
        for i in range(k + 1):
            t = r5(a[0] + (b[0] - a[0]) * i / max(k, 1)); n = r5(a[1] + (b[1] - a[1]) * i / max(k, 1))
            if -8.0 <= n <= -0.4: cands.append((abs(t - t0) + abs(n - n0), ly, t, n))
    for _, ly, t, n in sorted(cands):
        for dt, dn in ([(0, 0)] if ly == "met3" else [(0, 0.42), (0.42, 0), (-0.42, 0), (0, -0.42)]):
            tv, nv = r5(t + dt), r5(n + dn); todo = []
            if any(abs(tv - u) < (0.35 if s in "TB" else 0.61) - 1e-6 for u in used_t[s]): continue     # room for the wire to the ring and its junction pad
            def box(l, ta, na, tb, nb, what="escape"): todo.append((l, *tn2xy(s, ta, na), *tn2xy(s, tb, nb), what))
            def via(l, tc, nc): box(l, tc - 0.1, nc - 0.1, tc + 0.1, nc + 0.1, "via")
            if ly == "met2":
                box("met2", t - 0.185, n - 0.185, t + 0.185, n + 0.185); via("via2", t, n)
                box("met3", min(t, tv) - 0.19, min(n, nv) - 0.19, max(t, tv) + 0.19, max(n, nv) + 0.19)
            else: box("met3", t - 0.19, n - 0.19, t + 0.19, n + 0.19)
            via("via3", tv, nv); box("met4", tv - 0.2, nv - 0.2, tv + 0.2, OUTN + 0.2); via("via3", tv, OUTN)
            if pin_ly == "met2":
                box("met3", tv - 0.19, OUTN - 0.19, tv + 0.19, OUTN + 0.61); via("via2", tv, OUTN + 0.42)
                box("met2", tv - 0.185, OUTN + 0.235, tv + 0.185, OUTN + 0.605); n1 = OUTN + 0.42
            else: box("met3", tv - 0.19, OUTN - 0.19, tv + 0.19, OUTN + 0.19); n1 = OUTN
            box(pin_ly, tv - hw, n1, tv + hw, OUTN + 3.0)
            if not all(core_free(q[0], *q[1:5], nm) for q in todo if q[0] in core_w): continue
            if not all(cut_free(q[0], *q[1:5]) for q in todo if q[0] in REALV): continue
            for q in todo[:-1]: add(q[0], *q[1:5], nm, q[5])
            for q in todo:
                if q[0] in core_w: core_w[q[0]].append((min(q[1], q[3]), min(q[2], q[4]), max(q[1], q[3]), max(q[2], q[4]), nm))
            for (l, x0, y0, x1, y1, kind) in own[nm]:                         # the net's own core wires, for the open check only (not drawn again)
                h = {"met2": 0.07, "met3": 0.15, "met4": 0.15}[l] if kind == "seg" else 0.0
                if l != "met1": add(l, x0 - h, y0 - h, x1 + h, y1 + h, nm, "core pin")
            used_t[s].append(tv); escapes["met4 from own wire"] += 1; return tv, n1
    raise AssertionError(("no escape", nm))
order = list(pins); mark = (len(shapes), {k: len(v) for k, v in core_w.items()}, {k: len(v) for k, v in used_t.items()})
for attempt in range(60):                                                     # the search depends on the order: a pin that finds no exit goes first
    try: ESC = {nm: escape(nm) for nm in order}; break
    except AssertionError as e:
        bad = e.args[0][1]; order.remove(bad); order.insert(0, bad); del shapes[mark[0]:]
        for k in core_w: del core_w[k][mark[1][k]:]
        for k in used_t: del used_t[k][mark[2][k]:]
        for k in escapes: escapes[k] = 0
else: raise SystemExit("no order of the pins gives every net an exit")
def ring_path(r, p, q):
    """Rectangles of the ring of half-size r from point p to point q (both on the ring), the shorter way round."""
    def par(x, y):
        if abs(y - r) < 1e-6: return x + r
        if abs(x - r) < 1e-6: return 2 * r + (r - y)
        if abs(y + r) < 1e-6: return 4 * r + (r - x)
        return 6 * r + (y + r)
    def pt(t):
        t %= 8 * r
        return (t - r, r) if t <= 2 * r else (r, 3 * r - t) if t <= 4 * r else (5 * r - t, -r) if t <= 6 * r else (-r, t - 7 * r)
    a, b = par(*p), par(*q); d = (b - a) % (8 * r)
    if d > 4 * r: a, b, d = b, a, 8 * r - d
    cuts = [a] + [a + k for k in np.arange(2 * r - a % (2 * r), d, 2 * r) if 1e-6 < k < d - 1e-6] + [a + d]
    return [(pt(cuts[i]), pt(cuts[i + 1])) if cuts[i + 1] % (8 * r) > 1e-6 else (pt(cuts[i]), (-r, r)) for i in range(len(cuts) - 1)]
def junction(side, x, y, net):
    """Via stack from the wire layer of this side to the ring on met4."""
    if side in "TB":
        add("met2", x - 0.14, y - 0.2, x + 0.14, y + 0.2, net, "junction"); add("via2", x - 0.1, y - 0.1, x + 0.1, y + 0.1, net, "via")
        add("met3", x - 0.2, y - 0.3, x + 0.2, y + 0.3, net, "junction")
    else:
        add("met3", x - 0.2, y - 0.16, x + 0.2, y + 0.16, net, "junction")
    add("via3", x - 0.1, y - 0.1, x + 0.1, y + 0.1, net, "via"); add("met4", x - 0.3, y - 0.3, x + 0.3, y + 0.3, net, "junction")
wire_len = {}
for j, nm in enumerate(pl):
    P = pins[nm]; s, i = assign[nm]; r = radii[j]; c = PITCH * i
    # pin -> ring
    if P["side"] in "TB":
        sg = 1 if P["side"] == "T" else -1; tq, nq = ESC[nm]; xq, yq = tn2xy(P["side"], tq, nq); add("met2", xq - 0.07, yq, xq + 0.07, sg * r, nm); pj = (xq, sg * r)
    else:
        sg = 1 if P["side"] == "R" else -1; tq, nq = ESC[nm]; xq, yq = tn2xy(P["side"], tq, nq); add("met3", xq, yq - 0.15, sg * r, yq + 0.15, nm); pj = (sg * r, yq)
    junction(P["side"], pj[0], pj[1], nm)
    # ring -> slot
    qj = slot_xy(s, c, r); qe = slot_xy(s, c, R_SLOT0 + 2.0)
    if s in "TB": add("met2", c - 0.2, qj[1], c + 0.2, qe[1], nm); add("met2", c - 1.0, qe[1] - 1.0, c + 1.0, qe[1] + 1.0, nm, "slot pin")
    else: add("met3", qj[0], c - 0.2, qe[0], c + 0.2, nm); add("met3", qe[0] - 1.0, c - 1.0, qe[0] + 1.0, c + 1.0, nm, "slot pin")
    junction(s, qj[0], qj[1], nm)
    L = (r - 108.5) + (R_SLOT0 + 2.0 - r)
    for a, b in ring_path(r, pj, qj):
        add("met4", min(a[0], b[0]) - 0.3, min(a[1], b[1]) - 0.3, max(a[0], b[0]) + 0.3, max(a[1], b[1]) + 0.3, nm); L += abs(a[0] - b[0]) + abs(a[1] - b[1])
    wire_len[nm] = L

# ---------------------------------------------------------------- power
def via4_array(x0, y0, x1, y1, net):
    n = 0; x = x0 + 0.4
    while x + 0.8 <= x1 - 0.4 + 1e-9:
        y = y0 + 0.4
        while y + 0.8 <= y1 - 0.4 + 1e-9:
            add("via4", x, y, x + 0.8, y + 0.8, net, "via"); n += 1; y += 1.6
        x += 1.6
    assert n > 0
for net, r in RINGS.items():
    add("met5", -r - 10, r - 10, r + 10, r + 10, net, "ring"); add("met5", -r - 10, -r - 10, r + 10, -r + 10, net, "ring")
    add("met5", -r - 10, -r - 10, -r + 10, r + 10, net, "ring"); add("met5", r - 10, -r - 10, r + 10, r + 10, net, "ring")
for (s, i), net in sup.items():                                              # supply pad -> its ring, on met4 under the other rings
    c = PITCH * i; r = RINGS[net]; a = slot_xy(s, c, r - 8); b = slot_xy(s, c, R_PAD + 25)
    hw = (5, 0) if s in "TB" else (0, 5)
    add("met4", min(a[0], b[0]) - hw[0], min(a[1], b[1]) - hw[1], max(a[0], b[0]) + hw[0], max(a[1], b[1]) + hw[1], net, "pad feed")
    for rr in (r, R_PAD):
        m = slot_xy(s, c, rr); via4_array(m[0] - 5, m[1] - 5, m[0] + 5, m[1] + 5, net)
# core ground: met5 straps from the innermost ring to the core's ground ring (top and bottom)
m5 = [sh for sh in shapes if sh[6] == "core power" and sh[0] == "met5"]; m4 = [sh for sh in shapes if sh[6] == "core power" and sh[0] == "met4"]
ytop = max(sh[4] for sh in m5 if sh[5] == "VSS"); ybot = min(sh[2] for sh in m5 if sh[5] == "VSS")
add("met5", -3, ytop - 2.0, 3, RINGS["VSS"], "VSS", "core feed"); add("met5", -3, -RINGS["VSS"], 3, ybot + 2.0, "VSS", "core feed")
# core supply: met5 straps to the core's supply ring (left and right, met4 there), then met4 under the ground ring to the VDD ring
xl = min(sh[1] for sh in m4 if sh[5] == "VDD"); xr = max(sh[3] for sh in m4 if sh[5] == "VDD")
ys = sorted([(sh[2], sh[4]) for sh in m5 if sh[1] < xl + 1])                 # met5 stripes of the core that reach its left edge
gap = max(((ys[k + 1][0] - ys[k][1]), ys[k][1], ys[k + 1][0]) for k in range(len(ys) - 1) if ys[k][1] < 20 and ys[k + 1][0] > -20)
yc = (gap[1] + gap[2]) / 2; assert gap[0] >= 6 + 2 * 1.6 + 0.2
for sg, xe in ((-1, xl), (1, xr)):
    xin = xe + sg * 0.2 if sg < 0 else xe - 0.2                              # inner end over the core's VDD ring (2.4 um wide)
    x_in0, x_in1 = (xe + 0.3, xe + 2.1) if sg < 0 else (xe - 2.1, xe - 0.3)
    add("met5", min(sg * 2640.0, x_in1 if sg < 0 else x_in0), yc - 3, max(sg * 2640.0, x_in1 if sg < 0 else x_in0), yc + 3, "VDD", "core feed")
    cx = (x_in0 + x_in1) / 2; add("via4", cx - 0.4, yc - 0.4, cx + 0.4, yc + 0.4, "VDD", "via")
    a, b = sorted((sg * 2630.0, sg * (RINGS["VDD"] + 8)))
    add("met4", a, yc - 3, b, yc + 3, "VDD", "core feed")
    for xx in (sg * 2636.0, sg * RINGS["VDD"]): via4_array(xx - 3.2, yc - 2.4, xx + 3.2, yc + 2.4, "VDD")

# ---------------------------------------------------------------- pads, slots, layout
lib = gdstk.read_oas(os.path.join(FLOW, TOP + ".oas")); core = [c for c in lib.cells if c.name == TOP][0]
die = gdstk.Cell("ocs_driver_die"); lib.add(die); die.add(gdstk.Reference(core, (OX, OY)))
stage = gdstk.read_gds(os.path.join(OUT, "hv_stage.gds")).cells[0]; lib.add(stage)   # transistor-level 10 V output stage (gen_hv_stage.py), frame (u, v)
STAGE_AT = {"T": dict(), "B": dict(x_reflection=True), "R": dict(rotation=math.pi / 2, x_reflection=True), "L": dict(rotation=math.pi / 2)}
def uv(s, c, u, v): return slot_xy(s, c + u, R_SLOT0 + v)
probes = {"stages": [], "supply": {}}
cmap = {c["index"]: c for c in json.load(open(os.path.join(HERE, "driver_cell_map.json")))["cells"]}
padmap = []; signal_of = {v: k for k, v in assign.items()}
for n, (s, i) in enumerate(slots):
    c = PITCH * i; net = sup.get((s, i)) or signal_of[(s, i)]; px, py = slot_xy(s, c, R_PAD)
    add("met5", px - 30, py - 30, px + 30, py + 30, net if (s, i) in sup else net + ".pad", "pad")
    die.add(gdstk.rectangle((px - 27, py - 27), (px + 27, py + 27), layer=LAY["pad"][0], datatype=LAY["pad"][1]))
    kind = "supply"
    if (s, i) in sup: probes["supply"].setdefault(net.lower(), [px, py, "met5"])
    if (s, i) not in sup:
        kind = "10 V output stage" if net.startswith("drv") else "1.8 V buffer"
        a = slot_xy(s, c, R_SLOT0); b = slot_xy(s, c, R_SLOT1); hw = (35, 0) if s in "TB" else (0, 35)
        die.add(gdstk.rectangle((min(a[0], b[0]) - hw[0], min(a[1], b[1]) - hw[1]), (max(a[0], b[0]) + hw[0], max(a[1], b[1]) + hw[1]), layer=LAY["slot"][0], datatype=LAY["slot"][1]))
        if net.startswith("drv"):
            die.add(gdstk.Reference(stage, slot_xy(s, c, R_SLOT0), **STAGE_AT[s]))
            probes["stages"].append({"net": net, "side": s, "core_pin": [pins[net]["x"], pins[net]["y"], "met2" if pins[net]["side"] in "TB" else "met3"],
                                     "in": [*uv(s, c, 0.0, 2.0), "met3"], "out": [*uv(s, c, 0.0, 148.0), "met5"], "pad": [px, py, "met5"],
                                     "vss": [*uv(s, c, -27.5, 20.0), "met4"], "vdd": [*uv(s, c, -22.5, 50.0), "met4"],
                                     "vmid": [*uv(s, c, 21.5, 80.0), "met4"], "vhv": [*uv(s, c, 26.5, 110.0), "met4"]})
        else: probes.setdefault("control", []).append({"net": net, "core_pin": [pins[net]["x"], pins[net]["y"], "met2" if pins[net]["side"] in "TB" else "met3"],
                                                       "slot_pin": [*uv(s, c, 0.0, 2.0), "met2" if s in "TB" else "met3"]})
        o = slot_xy(s, c, R_SLOT1 - 4); hw = (5, 0) if s in "TB" else (0, 5)                  # slot output -> pad, met5, outside the rings
        add("met5", min(o[0], px) - hw[0], min(o[1], py) - hw[1], max(o[0], px) + hw[0], max(o[1], py) + hw[1], net + ".pad", "slot to pad")
    lx, ly = slot_xy(s, c, R_PAD + 45)
    die.add(gdstk.Label(net, (lx, ly), layer=LAY["text"][0], texttype=LAY["text"][1], rotation=0 if s in "LR" else math.pi / 2, anchor="o", magnification=20))
    e = {"pad": n + 1, "side": s, "x_um": px, "y_um": py, "signal": net, "slot": kind}
    if net.startswith("drv"):
        cm = cmap[int(net[4:-1])]; e["cell"] = {k: cm[k] for k in ("kind", "port", "plane", "hub", "terminal") if cm[k] != -1}; e["core_to_slot_wire_um"] = round(wire_len[net], 1)
    padmap.append(e)
die.add(gdstk.rectangle((-HALF, -HALF), (HALF, HALF), layer=LAY["boundary"][0], datatype=LAY["boundary"][1]))
for sh in shapes:
    if sh[6] in ("core pin", "core power"): continue                         # already in the core
    die.add(gdstk.rectangle((sh[1], sh[2]), (sh[3], sh[4]), layer=LAY[sh[0]][0], datatype=LAY[sh[0]][1]))

if os.environ.get("PLANT"):                                                  # control: one bridge between two rings, one missing via
    r2 = sorted(radii)[:2]; add("met4", r2[0] - 0.3, -1.0, r2[1] + 0.3, 1.0, "planted")
    shapes.remove(next(sh for sh in shapes if sh[0] == "via3"))
# ---------------------------------------------------------------- checks on every drawn rectangle
arr = {}
for k, sh in enumerate(shapes): arr.setdefault(sh[0], []).append(k)
viol = {"width": 0, "spacing_or_short": 0, "open": 0, "via_enclosure": 0}; examples = []
for ly in MINW:
    idx = arr[ly]; B = np.array([shapes[k][1:5] for k in idx]); nets = np.array([shapes[k][5] for k in idx])
    viol["width"] += int(np.sum(np.minimum(B[:, 2] - B[:, 0], B[:, 3] - B[:, 1]) < MINW[ly] - 1e-6))
    for a in range(len(idx)):
        gx = np.maximum(np.maximum(B[a, 0] - B[:, 2], B[:, 0] - B[a, 2]), 0); gy = np.maximum(np.maximum(B[a, 1] - B[:, 3], B[:, 1] - B[a, 3]), 0)
        bad = (np.hypot(gx, gy) < MINS[ly] - 1e-6) & (nets != nets[a]); bad[:a + 1] = False
        n = int(bad.sum()); viol["spacing_or_short"] += n
        if n and len(examples) < 8: examples.append((ly, shapes[idx[a]], shapes[idx[int(np.argmax(bad))]]))
ENC = {"via2": ("met2", 0.04, "met3", 0.065), "via3": ("met3", 0.06, "met4", 0.065), "via4": ("met4", 0.19, "met5", 0.31)}
parent = list(range(len(shapes)))
def find(a):
    while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
    return a
bynet = {}
for k, sh in enumerate(shapes): bynet.setdefault(sh[5], []).append(k)
for net, ks in bynet.items():
    cp = [k for k in ks if shapes[k][6] in ("core power", "core pin")]         # the core's own grid and wires: joined inside the core (its flow checked that)
    for k in cp[1:]: parent[find(k)] = find(cp[0])
    for a in ks:
        A = shapes[a]
        for b in ks:
            if b <= a: continue
            Bq = shapes[b]
            if A[1] > Bq[3] + 1e-6 or Bq[1] > A[3] + 1e-6 or A[2] > Bq[4] + 1e-6 or Bq[2] > A[4] + 1e-6: continue
            same = A[0] == Bq[0]; v, mt = (A, Bq) if A[0].startswith("via") else (Bq, A)
            link = same and not A[0].startswith("via") or (v[0] in ENC and mt[0] in (ENC[v[0]][0], ENC[v[0]][2]))
            if link: parent[find(a)] = find(b)
    for a in ks:                                                              # every via inside metal of both layers
        v = shapes[a]
        if v[0] not in ENC: continue
        for mly, enc in ((ENC[v[0]][0], ENC[v[0]][1]), (ENC[v[0]][2], ENC[v[0]][3])):
            ok = any(shapes[b][0] == mly and shapes[b][1] <= v[1] - enc + 1e-6 and shapes[b][2] <= v[2] - enc + 1e-6 and shapes[b][3] >= v[3] + enc - 1e-6 and shapes[b][4] >= v[4] + enc - 1e-6 for b in ks)
            viol["via_enclosure"] += 0 if ok else 1
    if net.endswith(".pad"): continue                                         # pad side of a slot: joined to the net inside the slot
    viol["open"] += len({find(a) for a in ks}) - 1
    if len({find(a) for a in ks}) > 1 and len(examples) < 8: examples.append(("open", net))
for nm in pins:                                                               # a signal net holds its core pin and its slot pin
    kinds = {shapes[k][6] for k in bynet[nm]}
    assert {"core pin", "slot pin"} <= kinds, nm

if os.environ.get("PLANT"): print("PLANTED", viol); sys.exit(0)
lib.write_gds(os.path.join(OUT, "driver_die.gds"))
L = np.array(list(wire_len.values()))
info = {"die_um": [2 * HALF, 2 * HALF], "die_mm2": round(4 * HALF * HALF * 1e-6, 2), "pads": len(slots), "pad_pitch_um": PITCH,
        "signal_pads": {"cell outputs": sum(1 for n in pins if n.startswith("drv")), "control": sum(1 for n in pins if not n.startswith("drv"))},
        "supply_pads": {n: sum(1 for v in sup.values() if v == n) for n in RINGS}, "slot_um": [70, R_SLOT1 - R_SLOT0],
        "slots_status": "238 output slots hold the transistor-level stage hv_stage; the 6 control slots are reserved area; pad protection not drawn",
        "core_um": [dx, dy], "routed_nets": len(pins), "core_pin_escapes": escapes, "wire_um": {"total": round(float(L.sum())), "longest": round(float(L.max())), "shortest": round(float(L.min()))},
        "rectangles_checked": len(shapes), "violations": viol, "rules": {"min_width_um": MINW, "min_spacing_um": MINS, "via_enclosure_um": {k: [v[1], v[3]] for k, v in ENC.items()}},
        "pad_map": padmap}
json.dump(info, open(os.path.join(OUT, "driver_die.json"), "w"), indent=1)
json.dump(probes, open(os.path.join(OUT, "driver_die_probes.json"), "w"))
print(json.dumps({k: v for k, v in info.items() if k != "pad_map"}, indent=1))
for e in examples: print("EXAMPLE", e)
if os.environ.get("DBG"):
    for net in os.environ["DBG"].split(","):
        comp = {}
        for k in bynet[net]: comp.setdefault(find(k), []).append(shapes[k])
        for c in comp.values(): print(net, len(c), c[:6])
