#!/usr/bin/env python3
"""Layout of the photonic random number source of LaTeX/billiards_pic.tex:   python3 gen_billiard.py [spec.json [out_prefix]]

Python only because the GDS library (gdstk) has no Julia version. All sizes come from spec.json, which julia/MetaFD/scripts/98_billiard_pic.jl (section spec) writes from the
simulated parts. Output: <prefix>.gds, <prefix>.json (netlist by construction, path of every guide, areas). check_layout.py extracts the netlist again from the GDS.

Floor plan, light from left to right: laser input, tunable tap (reference / challenge), 1 x 6 splitter, six phase shifters, cavity, ten readings, ten hybrids with four
photodiodes each. The reference light runs along the bottom to a 1 x 10 splitter on the right and enters every hybrid from there, so it crosses no other guide.
Only challenge guides cross reading guides (15 crossings). There is no process for this chip: layers and rules (rules.drc) are assumed.
"""
import json, math, os, sys
import gdstk
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = json.load(open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "spec.json"))); PRE = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "out", "billiard")
L = dict(WG=(1, 0), BOX=(1, 20), XING=(1, 30), CU=(5, 0), HTR=(10, 0), M1=(11, 0), V1=(12, 0), M2=(13, 0), PAD=(14, 0), PD=(30, 0), PIN=(63, 0), DIE=(99, 0))
R, WG, WA, LT = (SPEC["guide"][k] for k in ("bend_radius", "width", "access_width", "taper")); P = SPEC["parts"]; CAV = SPEC["cavity"]
cell = gdstk.Cell("billiard_rng"); paths = {}; pins = {}; comps = {}
def rect(l, x0, y0, x1, y1): cell.add(gdstk.rectangle((x0, y0), (x1, y1), layer=L[l][0], datatype=L[l][1]))
def poly(l, p): cell.add(gdstk.Polygon(p, layer=L[l][0], datatype=L[l][1]))
def pin(name, x, y): pins[name] = (round(x, 3), round(y, 3)); cell.add(gdstk.Label(name, (x, y), layer=63))

class Guide:
    """A guide as a pen: F straight, B arc (degrees, left positive), S sideways (left positive) by two arcs, J the same by any amount."""
    def __init__(g, name, x, y, deg): g.name, g.x, g.y, g.a, g.pts, g.len, g.bend = name, x, y, math.radians(deg), [(x, y)], 0.0, 0.0
    def F(g, d):
        assert d > -1e-6, (g.name, "straight of negative length", d)
        if d > 1e-9: g.x += d * math.cos(g.a); g.y += d * math.sin(g.a); g.pts.append((g.x, g.y)); g.len += d
        return g
    def B(g, deg):
        t = math.radians(abs(deg)); s = 1 if deg > 0 else -1; cx, cy = g.x - s * R * math.sin(g.a), g.y + s * R * math.cos(g.a); n = max(2, int(abs(deg) / 0.75)); a0 = g.a
        for i in range(1, n + 1): a = a0 + s * t * i / n; g.pts.append((cx + s * R * math.sin(a), cy - s * R * math.cos(a)))
        g.x, g.y = g.pts[-1]; g.a = a0 + s * t; g.len += R * t; g.bend += t; return g
    def S(g, d):
        if abs(d) < 1e-9: return g
        assert abs(d) <= 2 * R, (g.name, d); t = math.degrees(math.acos(1 - abs(d) / (2 * R))); s = 1 if d > 0 else -1; return g.B(s * t).B(-s * t)
    def J(g, d): s = 1 if d > 0 else -1; return g.S(d) if abs(d) <= 2 * R else g.B(90 * s).F(abs(d) - 2 * R).B(-90 * s)
    def X(g, x): return g.F((x - g.x) * round(math.cos(g.a)))              # straight on to x, or to y
    def Y(g, y): return g.F((y - g.y) * round(math.sin(g.a)))
    def end(g, w=WG):                                                            # 20 nm longer at both ends, so that no gap is left on the 1 nm grid
        e = 0.02; q = list(g.pts); u = lambda a, b: (a[0] + (a[0] - b[0]) * e / math.dist(a, b), a[1] + (a[1] - b[1]) * e / math.dist(a, b)); q = [u(q[0], q[1])] + q + [u(q[-1], q[-2])]
        cell.add(gdstk.FlexPath(q, w, layer=1, datatype=0)); paths[g.name] = g; return g

def taper(x, y, deg, l, w0, w1): c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg)); poly("WG", [(x - s * w0 / 2, y + c * w0 / 2), (x + s * w0 / 2, y - c * w0 / 2), (x + c * l + s * w1 / 2, y + s * l - c * w1 / 2), (x + c * l - s * w1 / 2, y + s * l + c * w1 / 2)])
def mmi(name, kind, x, y, d=1):
    """Box with tapers, input side at x, light towards d = +1 (right) or -1. Returns the points where the guides go on, seen along the light: inputs, outputs (first = highest)."""
    q = P[kind]; W, Lb = q["W"], q["L"]; a = x + d * LT; b = a + d * Lb; rect("WG", min(a, b), y - W / 2, max(a, b), y + W / 2); I = sorted((y + c for c in q["ins"]), reverse=True); O = sorted((y + c for c in q["outs"]), reverse=True)
    for v in I: taper(x, v, 0 if d > 0 else 180, LT + 0.01, WG, WA)
    for v in O: taper(b - 0.01 * d, v, 0 if d > 0 else 180, LT + 0.01, WA, WG)
    e = b + d * LT; rect("BOX", min(x, e), y - W / 2 - 1.0, max(x, e), y + W / 2 + 1.0); comps[name] = kind
    for i, v in enumerate(I): pin(f"{name}.i{i+1}", x - d * 0.2, v)
    for i, v in enumerate(O): pin(f"{name}.o{i+1}", e + d * 0.2, v)
    return [(x, v) for v in I], [(e, v) for v in O]
def m1(x0, y0, x1, y1): rect("M1", min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1))
def m2(x0, y0, x1, y1): rect("M2", min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1))
def via(x, y): rect("V1", x - 1, y - 1, x + 1, y + 1); m1(x - 2, y - 2, x + 2, y + 2); m2(x - 2, y - 2, x + 2, y + 2)
def pad(name, x, y, w=60, h=50): m1(x - w / 2, y - h / 2, x + w / 2, y + h / 2); m2(x - w / 2, y - h / 2, x + w / 2, y + h / 2); rect("PAD", x - w / 2 + 3, y - h / 2 + 3, x + w / 2 - 3, y + h / 2 - 3); rect("V1", x - 1, y - 1, x + 1, y + 1); pin("pad." + name, x + 5, y + 5)
def heater(name, x0, x1, y): rect("HTR", x0, y - 1.5, x1, y + 1.5); [m1(x - 4, y - 4, x + 4, y + 4) for x in (x0, x1)]; comps[name] = "heater"

# ---------------------------------------------------------------- cavity: hexagon with disc, metal walls with openings
a, rd, tm, pw = CAV["side"], CAV["disc"], CAV["wall"], CAV["port"]; V = [tuple(a * c for c in v) for v in CAV["vertices"]]; ang = np.linspace(0, 2 * math.pi, 721)[:-1]; circ = lambda r: gdstk.Polygon([(r * math.cos(t), r * math.sin(t)) for t in ang])
hexa = gdstk.Polygon(V); rim = gdstk.offset(hexa, tm, join="miter", tolerance=4); gates = []
for q in CAV["ports"]:
    c, s = math.cos(math.radians(q["normal"])), math.sin(math.radians(q["normal"])); x, y = a * q["x"], a * q["y"]; gates.append(gdstk.Polygon([(x + u * c - v * s, y + u * s + v * c) for u, v in ((-0.02, -pw / 2), (tm, -pw / 2), (tm + CAV["taper"], -WG / 2), (tm + CAV["taper"], WG / 2), (tm, pw / 2), (-0.02, pw / 2))]))
film = gdstk.boolean(gdstk.boolean(hexa, circ(rd), "not"), gates, "or", precision=1e-4); wall = gdstk.boolean(gdstk.boolean(rim, hexa, "not"), gates, "not", precision=1e-4) + gdstk.boolean(circ(rd), circ(rd - tm), "not")
for p in film: poly("WG", p.points)
for p in wall: poly("CU", p.points)
comps["cavity"] = "cavity"; bx = [q.points for q in gdstk.offset(hexa, tm + 0.3, join="miter", tolerance=4)][0]; poly("BOX", bx); G = {}
for q in CAV["ports"]:
    c, s = math.cos(math.radians(q["normal"])), math.sin(math.radians(q["normal"])); x, y = a * q["x"] + tm * c, a * q["y"] + tm * s; 
    pin("cavity." + q["name"], x + 0.6 * c, y + 0.6 * s); G[q["name"]] = Guide(q["name"], x + CAV["taper"] * c, y + CAV["taper"] * s, q["normal"]).F(2.0)

# ---------------------------------------------------------------- the ten readings, to rows of hybrids on the right (names: F = challenge input, R = reading; side 0 = bottom, counter-clockwise)
ROW = [540 - 120 * i for i in range(10)]; order = ["R4b", "R4a", "R3b", "R3a", "R2b", "R1b", "R1a", "R0b", "R0a", "R5b"]; XH = 300.0; q = P["hybrid"]; sig = min(q["ins"]); ref = max(q["ins"])
G["R3a"].S(22 + G["R3a"].x).Y(140).B(-90); G["R3b"].S(42 + G["R3b"].x).Y(160).B(-90)
G["R4a"].B(30).X(-70).B(-90).Y(180).B(-90); G["R4b"].B(30).X(-90).B(-90).Y(200).B(-90); G["R2b"].B(-30).S(55 - 27.0)
G["R1a"].B(30); G["R1b"].B(30); G["R0a"].S(15 - G["R0a"].x).Y(-160).B(90); G["R0b"].S(35 - G["R0b"].x).Y(-140).B(90); G["R5b"].B(-30).X(-70).B(90).Y(-180).B(90)
XF = dict(R4b=130, R4a=150, R3b=170, R3a=190, R2b=190, R1b=190, R1a=170, R0b=150, R0a=130, R5b=110)
for n, y in zip(order, ROW): g = G[n]; g.X(XF[n]).J(y + sig - g.y).X(XH).end()

# ---------------------------------------------------------------- the six challenge guides, to the phase shifters on the left
G["F2"].B(-30).X(80).B(90).Y(105).B(90); G["F3"].Y(70).B(90); G["F4"].B(30).S(-(55 - G["F4"].y)); G["F5"].B(-30); G["F0"].Y(-70).B(-90)
G["F1"].F(32).B(-60).Y(-105).B(-90); feeds = ["F2", "F3", "F4", "F5", "F0", "F1"]; YS = [125, 75, 25, -25, -75, -125]; XS1, XS0 = -190.0, -690.0
_, so = mmi("split6", "split6", -910.0, 0.0)
for k, (n, y) in enumerate(zip(feeds, YS)):
    g = G[n].X(-135).S(-(y - G[n].y)).X(XS0); st = 14.0 * [0, 1, 2, 2, 1, 0][k]; g.X(-735 + st).J(-(so[k][1] - y) if abs(so[k][1] - y) > 1e-9 else 0).X(so[k][0]).end(); heater("phase." + n, XS0, XS1, y)

# ---------------------------------------------------------------- laser input, tunable tap, reference light
XE = -1040.0; YT = -400.0; ti, to = mmi("tap_in", "split2", XE + 90, YT); arm = 260.0; poly("WG", [(XE, YT - 0.1), (XE, YT + 0.1), (XE + 80, YT + WG / 2), (XE + 80, YT - WG / 2)]); Guide("laser", XE + 80, YT, 0).X(ti[0][0]).end(); pin("laser", XE + 60, YT)
xc = to[0][0] + arm + 80; ci, co = mmi("tap_out", "coupler", xc, YT)
sl = lambda d: 2 * R * math.sin(math.acos(1 - abs(d) / (2 * R)))                                   # length of a sideways step
for k, s in ((0, 1), (1, -1)): d = (to[k][1] - ci[k][1]) + s * 20; Guide(f"arm{k+1}", *to[k], 0).S(s * 20).X(xc - sl(d)).S(-d).X(xc).end()
yh = to[0][1] + 20; heater("tap", to[0][0] + 50, xc - 50, yh); comps["laser"] = "laser"
Guide("signal", *co[0], 0).F(30).B(90).Y(-270).B(90).X(-990).B(-90).Y(-20).B(-90).X(-910).end()
XR = 905.0; YR = ROW[4] + ref + 2 * R - 60; _, ro = mmi("split10", "split10", XR, YR, -1); Guide("reference", *co[1], 0).F(60).B(-90).Y(-630).B(90).X(XR + 30).B(90).Y(YR - R).B(90).X(XR).end()

# ---------------------------------------------------------------- hybrids, photodiodes, reference light into every hybrid
YD = [24.0, 8.0, -8.0, -24.0]; LD = P["photodiode"]["length"]; WD = P["photodiode"]["width"];
for i, (n, y) in enumerate(zip(order, ROW)):
    h = f"hyb{i+1}"; hi, ho = mmi(h, "hybrid", XH, y); st = [0, 1, 2, 3, 4, 4, 3, 2, 1, 0][i]; g = Guide(f"L{i+1}", *ro[i], 180); d = y + ref + 2 * R - g.y; g.X(XR - 135 - 12 * st).J(-d).X(XH - 12).B(90).B(90).X(XH).end()
    XP = ho[0][0] + 45
    for k in range(4):
        Guide(f"D{i+1}.{k+1}", *ho[k], 0).S(y + YD[k] - ho[k][1]).X(XP + LD).end(); yd = y + YD[k]; rect("PD", XP, yd - WD / 2, XP + LD, yd + WD / 2); comps[f"pd{i+1}.{k+1}"] = "photodiode"; pin(f"pd{i+1}.{k+1}", XP - 0.3, yd)
        m1(XP + 5, yd + WD / 2 - 0.5, XP + LD, yd + WD / 2 + 2.5); m1(XP + 5, yd - WD / 2 - 2.5, XP + LD, yd - WD / 2 + 0.5)                               # cathode above, anode below
    cat, ano = [y + v + WD / 2 + 1 for v in YD], [y + v - WD / 2 - 1 for v in YD]; tie = lambda x, ys: [via(x, v) for v in ys] and m2(x - 2, min(ys), x + 2, max(ys))
    tie(XP + 20, [cat[0], cat[1]]); tie(XP + 40, [ano[2], ano[3]]); tie(XP + 80, [ano[0], cat[3]]); tie(XP + 110, [ano[1], cat[2]])                                    # +V, -V, I = D1 - D4, Q = D2 - D3
    for nm, x, yy, yp in (("I", XP + 80, ano[0], y + 30), ("Q", XP + 110, ano[1], y - 30)):
        xb = XP + LD + 30 + (10 if nm == "Q" else 0); m1(x, yy - 1.5, xb + 1.5, yy + 1.5); m1(xb - 1.5, min(yy, yp) - 1.5, xb + 1.5, max(yy, yp) + 1.5); m1(xb, yp - 1.5, 1010, yp + 1.5); pad(f"{nm}{i+1}", 1010, yp)
YB = -720.0; YTOP = 680.0
for nm, x in (("VP", XP + 20), ("VN", XP + 40)): m2(x - 2, YB, x + 2, ROW[0] + 34)
m2(XP + 20 - 60, YB - 2, XP + 22, YB + 2); pad("VP", XP - 60, YB); m2(XP + 38, YB - 2, XP + 100, YB + 2); pad("VN", XP + 120, YB)
for k, (n, y) in enumerate(zip(feeds, YS)):
    x = XS0 - 20 - 12 * k; m1(x - 2, y - 1.5, XS0, y + 1.5); via(x, y); xp = XS0 - 230 + 80 * (5 - k); yj = 528 + 8 * min(k, 5 - k); m2(x - 2, y, x + 2, yj); m2(min(x, xp) - 2, yj - 2, max(x, xp) + 2, yj + 2); m2(xp - 2, yj, xp + 2, YTOP); pad("H" + n, xp, YTOP); via(XS1, y)
m2(XS1 - 2, YS[-1], XS1 + 2, YTOP); pad("HG", XS1, YTOP)
for nm, x in (("HT", to[0][0] + 50), ("HTG", xc - 50)): via(x, yh); m2(x - 2, YB, x + 2, yh); pad(nm, x, YB)

# ---------------------------------------------------------------- crossings: challenge guides over reading guides, found from the centre lines
def crossings(A, B):
    o = []; a, b = np.array(A.pts), np.array(B.pts)
    for (p, r) in zip(a[:-1], a[1:]):
        d = r - p; e = b[1:] - b[:-1]; w = b[:-1] - p; den = d[0] * e[:, 1] - d[1] * e[:, 0]
        with np.errstate(divide="ignore", invalid="ignore"): t = (w[:, 0] * e[:, 1] - w[:, 1] * e[:, 0]) / den; u = (w[:, 0] * d[1] - w[:, 1] * d[0]) / den
        for k in np.nonzero((abs(den) > 1e-12) & (t > 0) & (t < 1) & (u > 0) & (u < 1))[0]: o.append((p[0] + t[k] * d[0], p[1] + t[k] * d[1], abs(d @ e[k]) / np.linalg.norm(d) / np.linalg.norm(e[k])))
    return o
xl, n = [], list(paths); wc, lb, lx = (P["crossing"][k] for k in ("centre", "box", "taper")); H = lb / 2 + lx; prof = [(t, (wc + (WG - wc) * (1 - math.cos(math.pi * (t - lb / 2) / lx)) / 2) / 2) for t in np.linspace(lb / 2, H, 41)]
shape = [(t, w) for t, w in prof] + [(-t, w) for t, w in prof][::-1]; hor = [(-t, w) for t, w in prof[::-1]] + prof; hor = hor + [(t, -w) for t, w in hor[::-1]]
for i in range(len(n)):
    for j in range(i + 1, len(n)):
        for (x, y, c) in crossings(paths[n[i]], paths[n[j]]):
            assert c < 1e-6, (n[i], n[j], "do not cross at right angles", x, y); xl.append(dict(a=n[i], b=n[j], x=round(x, 3), y=round(y, 3)))
for k, c in enumerate(xl):
    x, y = c["x"], c["y"]; poly("WG", [(x + u, y + v) for u, v in hor]); poly("WG", [(x + v, y + u) for u, v in hor]); rect("XING", x - H, y - H, x + H, y + H); comps[f"x{k+1}"] = "crossing"
DIE = (XE, YB - 45, 1060.0, YTOP + 45); rect("DIE", *DIE)
nets = [["laser", "tap_in.i1"], ["tap_in.o1", "tap_out.i1"], ["tap_in.o2", "tap_out.i2"], ["tap_out.o1", "split6.i1"], ["tap_out.o2", "split10.i1"]] + [[f"split6.o{k+1}", "cavity." + f] for k, f in enumerate(feeds)]
hy = lambda i, k: f"hyb{i+1}.i{k}"; nets += [["cavity." + n, hy(i, 2)] for i, n in enumerate(order)] + [[f"split10.o{i+1}", hy(i, 1)] for i in range(10)] + [[f"hyb{i+1}.o{k+1}", f"pd{i+1}.{k+1}"] for i in range(10) for k in range(4)]
wgs = [p for p in cell.get_polygons() if (p.layer, p.datatype) == L["WG"]]; cell.filter([L["WG"]], True)       # one merged film
for p in gdstk.boolean(wgs, [], "or", precision=1e-3, layer=1, datatype=0): cell.add(p)
lib = gdstk.Library(unit=1e-6, precision=1e-9); lib.add(cell); os.makedirs(os.path.dirname(PRE), exist_ok=True); lib.write_gds(PRE + ".gds", max_points=8000); cnt = {}
for v in comps.values(): cnt[v] = cnt.get(v, 0) + 1
info = dict(format="billiard-pic-layout/1", die_mm=[round((DIE[2] - DIE[0]) / 1e3, 3), round((DIE[3] - DIE[1]) / 1e3, 3)], area_mm2=round((DIE[2] - DIE[0]) * (DIE[3] - DIE[1]) / 1e6, 3), counts=cnt, pads=sum(p.startswith("pad.") for p in pins), pd_width=WD, guide_width=WG, heaters={**{f"phase.{n}": (XS0, XS1, y, "H" + n, "HG") for n, y in zip(feeds, YS)}, "tap": (to[0][0] + 50, xc - 50, yh, "HT", "HTG")}, rows=order, feeds=feeds, nets=nets, pins=pins,
            crossings=xl, paths={k: dict(length=round(g.len, 1), bends=round(g.bend / (math.pi / 2), 2), crossings=sum(k in (c["a"], c["b"]) for c in xl)) for k, g in paths.items()})
json.dump(info, open(PRE + ".json", "w"), indent=1)
with open(PRE + ".toml", "w") as f:                                                              # the part that the link budget reads
    for k in ("area_mm2", "die_mm", "pads", "rows", "feeds"): f.write(f"{k} = {json.dumps(info[k])}\n")
    f.write("crossings = " + json.dumps([[c["a"], c["b"]] for c in xl]) + "\n" + "".join(f"[paths.\"{k}\"]\n" + "".join(f"{a} = {b}\n" for a, b in v.items()) for k, v in info["paths"].items()))
print(f"{info['die_mm'][0]} x {info['die_mm'][1]} mm, {len(xl)} crossings, {info['pads']} pads, parts {cnt}")
