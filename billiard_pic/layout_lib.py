"""Drawing library of the billiard chips, used by gen_billiard.py (one cavity) and gen_quad.py (four): guides as pens, parts, cavity, receiver, laser lock, crossings. All sizes come from
the spec file named on the command line, else spec.json, written by julia/MetaFD/scripts/98_billiard_pic.jl spec. Python only because gdstk has no Julia version."""
import json, math, os, sys
import gdstk
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = json.load(open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "spec.json")))
L = dict(WG=(1, 0), BOX=(1, 20), XING=(1, 30), CU=(5, 0), HTR=(10, 0), M1=(11, 0), V1=(12, 0),
         M2=(13, 0), PAD=(14, 0), TRENCH=(15, 0), PD=(30, 0), PIN=(63, 0), DIE=(99, 0))
R, WG, WA, LT = (SPEC["guide"][k] for k in ("bend_radius", "width", "access_width", "taper"))
TAP_OFFSET = float(SPEC["guide"].get("tap_offset_um", 0.1371))
P = SPEC["parts"]; CAV = SPEC["cavity"]
cell = gdstk.Cell("billiard"); paths = {}; pins = {}; comps = {}

def rect(l, x0, y0, x1, y1): cell.add(gdstk.rectangle((x0, y0), (x1, y1), layer=L[l][0], datatype=L[l][1]))
def poly(l, p): cell.add(gdstk.Polygon(p, layer=L[l][0], datatype=L[l][1]))
def pin(name, x, y): pins[name] = (round(x, 3), round(y, 3)); cell.add(gdstk.Label(name, (x, y), layer=63))

class Guide:
    """A guide as a pen: F straight, B arc (degrees, left positive), S sideways (left positive) by two arcs, J the same by any amount."""
    def __init__(g, name, x, y, deg): g.name, g.x, g.y, g.a, g.pts, g.len, g.bend = name, x, y, math.radians(deg), [(x, y)], 0.0, 0.0
    def copy(g):
        c = Guide(g.name, g.x, g.y, math.degrees(g.a))
        c.pts, c.len, c.bend = list(g.pts), g.len, g.bend; return c
    def F(g, d):
        assert d > -1e-6, (g.name, "straight of negative length", d)
        if d > 1e-9: g.x += d * math.cos(g.a); g.y += d * math.sin(g.a); g.pts.append((g.x, g.y)); g.len += d
        return g
    def B(g, deg):
        t = math.radians(abs(deg)); s = 1 if deg > 0 else -1; cx, cy = g.x - s * R * math.sin(g.a), g.y + s * R * math.cos(g.a); n = max(2, int(abs(deg) / 1.5)); a0 = g.a
        for i in range(1, n + 1): a = a0 + s * t * i / n; g.pts.append((cx + s * R * math.sin(a), cy - s * R * math.cos(a)))
        g.x, g.y = g.pts[-1]; g.a = a0 + s * t; g.len += R * t; g.bend += t; return g
    def S(g, d):
        if abs(d) < 1e-9: return g
        assert abs(d) <= 2 * R + 1e-6, (g.name, d); t = math.degrees(math.acos(max(-1.0, 1 - abs(d) / (2 * R)))); s = 1 if d > 0 else -1; return g.B(s * t).B(-s * t)
    def J(g, d): s = 1 if d > 0 else -1; return g.S(d) if abs(d) <= 2 * R else g.B(90 * s).F(abs(d) - 2 * R).B(-90 * s)
    def X(g, x): return g.F((x - g.x) * round(math.cos(g.a)))
    def Y(g, y): return g.F((y - g.y) * round(math.sin(g.a)))
    def delay(g, dL, sign):
        """Insert exact extra path length dL >= 0 in a horizontal band of height <= 4*R on side `sign` (+1 left, -1 right), zero net y-offset."""
        if dL <= 1e-6: return g
        d_smax = 2.0 * (math.pi - 2.0) * R                                # max extra length of S(h).S(-h), h <= 2R
        d_umax = d_smax + 4.0 * R                                         # max extra length of single vertical U-bump, depth <= 4R
        d_fmin = (3.0 * math.pi - 4.0) * R + 4.0 * R                      # min extra length of folded horizontal trombone (d >= 2R)
        if dL <= d_smax:
            lo, hi = 0.0, 2.0 * R
            for _ in range(48):
                mid = 0.5 * (lo + hi); th = math.acos(max(-1.0, 1.0 - mid / (2.0 * R)))
                (lo if 4.0 * R * (th - math.sin(th)) < dL else hi)
                if 4.0 * R * (th - math.sin(th)) < dL: lo = mid
                else: hi = mid
            h = 0.5 * (lo + hi)
            return g.S(sign * h).S(-sign * h)
        if dL <= d_umax:
            h = 0.5 * (dL - d_smax)
            return g.B(sign * 90).F(h).B(-sign * 90).B(-sign * 90).F(h).B(sign * 90)
        if dL < d_fmin:
            h = 0.5 * (0.5 * dL - d_smax)
            return (g.B(sign * 90).F(h).B(-sign * 90).B(-sign * 90).F(h).B(sign * 90)
                     .B(sign * 90).F(h).B(-sign * 90).B(-sign * 90).F(h).B(sign * 90))
        d = 0.5 * (dL - (3.0 * math.pi - 4.0) * R)
        return (g.F(d).B(sign * 90).B(sign * 90).F(d - 2.0 * R)
                 .B(-sign * 90).B(-sign * 90).F(d + R).B(-sign * 90).F(2.0 * R).B(sign * 90))
    def end(g, w=WG):
        e = 0.02; q = list(g.pts); u = lambda a, b: (a[0] + (a[0] - b[0]) * e / math.dist(a, b), a[1] + (a[1] - b[1]) * e / math.dist(a, b)); q = [u(q[0], q[1])] + q + [u(q[-1], q[-2])]
        cell.add(gdstk.FlexPath(q, w, layer=1, datatype=0)); paths[g.name] = g; return g

def taper(x, y, deg, l, w0, w1): c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg)); poly("WG", [(x - s * w0 / 2, y + c * w0 / 2), (x + s * w0 / 2, y - c * w0 / 2), (x + c * l + s * w1 / 2, y + s * l - c * w1 / 2), (x + c * l - s * w1 / 2, y + s * l + c * w1 / 2)])
def mmi(name, kind, x, y, d=1):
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
def via2x2(x, y):
    for dx in (-2.5, 2.5):
        for dy in (-2.5, 2.5): rect("V1", x + dx - 1, y + dy - 1, x + dx + 1, y + dy + 1)
    m1(x - 5.5, y - 5.5, x + 5.5, y + 5.5); m2(x - 5.5, y - 5.5, x + 5.5, y + 5.5)
def pad(name, x, y, w=60, h=50): m1(x - w / 2, y - h / 2, x + w / 2, y + h / 2); m2(x - w / 2, y - h / 2, x + w / 2, y + h / 2); rect("PAD", x - w / 2 + 3, y - h / 2 + 3, x + w / 2 - 3, y + h / 2 - 3); via2x2(x, y); pin("pad." + name, x + 8, y + 8)
def heater(name, x0, x1, y):
    rect("HTR", x0, y - 1.5, x1, y + 1.5)
    for x in (x0, x1): m1(x - 6, y - 6, x + 6, y + 6)
    # Thermal-isolation air trenches flanking the heater at +/- [2.5, 5.5] um (halves P_pi from ~97 to ~50 mW, eliminates lateral crosstalk)
    rect("TRENCH", x0 + 10.0, y + 2.5, x1 - 10.0, y + 5.5)
    rect("TRENCH", x0 + 10.0, y - 5.5, x1 - 10.0, y - 2.5)
    comps[name] = "heater"

# ---------------------------------------------------------------- cavity: hexagon with disc, metal walls with openings; oven
a, rd, tm, pw = CAV["side"], CAV["disc"], CAV["wall"], CAV["port"]
S_A = max(0.0, a - 30.0); S_R = max(0.0, R - 20.0); S_CAV = S_A + 2.0 * S_R
V = [tuple(a * c for c in v) for v in CAV["vertices"]]; ang = np.linspace(0, 2 * math.pi, 721)[:-1]; circ = lambda r: gdstk.Polygon([(r * math.cos(t), r * math.sin(t)) for t in ang])
hexa = gdstk.Polygon(V); rim = gdstk.offset(hexa, tm, join="miter", tolerance=4); gates = []
for q in CAV["ports"]:
    c, s = math.cos(math.radians(q["normal"])), math.sin(math.radians(q["normal"])); x, y = a * q["x"], a * q["y"]
    gates.append(gdstk.Polygon([(x + u * c - v * s, y + u * s + v * c) for u, v in ((-0.02, -pw / 2), (tm, -pw / 2), (tm + CAV["taper"], -WG / 2), (tm + CAV["taper"], WG / 2), (tm, pw / 2), (-0.02, pw / 2))]))
film = gdstk.boolean(gdstk.boolean(hexa, circ(rd), "not"), gates, "or", precision=1e-4); wall = gdstk.boolean(gdstk.boolean(rim, hexa, "not"), gates, "not", precision=1e-4) + gdstk.boolean(circ(rd), circ(rd - tm), "not")
def cavity(ox=0.0, oy=0.0, pre=""):
    """The cavity with its walls, centre at (ox, oy); returns the sixteen guides that start at its openings."""
    at = lambda p: np.asarray(p) + (ox, oy)
    for p in film: poly("WG", at(p.points))
    for p in wall: poly("CU", at(p.points))
    comps[pre + "cavity"] = "cavity"; poly("BOX", at([q.points for q in gdstk.offset(hexa, tm + 0.3, join="miter", tolerance=4)][0])); G = {}
    for q in CAV["ports"]:
        c, s = math.cos(math.radians(q["normal"])), math.sin(math.radians(q["normal"])); x, y = ox + a * q["x"] + tm * c, oy + a * q["y"] + tm * s
        pin(pre + "cavity." + q["name"], x + 0.6 * c, y + 0.6 * s); G[q["name"]] = Guide(pre + q["name"], x + CAV["taper"] * c, y + CAV["taper"] * s, q["normal"]).F(2.0)
    return G
def oven(ox=0.0, oy=0.0, pre=""):
    """A heater sheet over the cavity between two bars of metal 1; the current runs from top to bottom. Returns half its side and the height of the contacts."""
    q = SPEC["lock"]["oven"] / 2; rect("HTR", ox - q, oy - q, ox + q, oy + q); comps[pre + "oven"] = "oven"
    for sg in (1, -1): m1(ox - q, oy + sg * (q - 3.0), ox + q, oy + sg * (q + 9.0)); [via2x2(ox + x, oy + sg * (q + 3.0)) for x in (-24.0, -8.0, 8.0, 24.0)]; m2(ox - 30.0, oy + sg * (q - 3.0), ox + 30.0, oy + sg * (q + 9.0))
    return [q, q + 2.0]

# ---------------------------------------------------------------- receiver and laser lock
LD = P["photodiode"]["length"]; WD = P["photodiode"]["width"]; YD = [24.0, 8.0, -8.0, -24.0]
def receiver(i, xh, y, X_PAD_R):
    """Hybrid i+1 with its four photodiodes, wires and two pads; returns the x of the two bias rails."""
    h = f"hyb{i+1}"; _, ho = mmi(h, "hybrid", xh, y)
    XP = ho[0][0] + 45.0
    for k in range(4):
        Guide(f"D{i+1}.{k+1}", *ho[k], 0).S(y + YD[k] - ho[k][1]).X(XP + LD).end(); yd = y + YD[k]
        rect("PD", XP, yd - WD / 2, XP + LD, yd + WD / 2); comps[f"pd{i+1}.{k+1}"] = "photodiode"; pin(f"pd{i+1}.{k+1}", XP - 0.3, yd)
        m1(XP + 5, yd + WD / 2 - 0.5, XP + LD, yd + WD / 2 + 2.5); m1(XP + 5, yd - WD / 2 - 2.5, XP + LD, yd - WD / 2 + 0.5)
    cat, ano = [y + v + WD / 2 + 1 for v in YD], [y + v - WD / 2 - 1 for v in YD]
    tie = lambda x, ys: [via(x, v) for v in ys] and m2(x - 2, min(ys), x + 2, max(ys))
    xp_vp, xp_vn, xp_i, xp_q = XP + 9.0, XP + 22.0, XP + 35.0, XP + 48.0
    if LD >= 120.0: xp_vp, xp_vn, xp_i, xp_q = XP + 20.0, XP + 40.0, XP + 80.0, XP + 110.0
    tie(xp_vp, [cat[0], cat[1]]); tie(xp_vn, [ano[2], ano[3]]); tie(xp_i, [ano[0], cat[3]]); tie(xp_q, [ano[1], cat[2]])
    for nm, x, yy, yp in (("I", xp_i, ano[0], y + 32), ("Q", xp_q, ano[1], y - 32)):
        xb = XP + LD + 30 + (10 if nm == "Q" else 0)
        m1(x, yy - 1.5, xb + 1.5, yy + 1.5); m1(xb - 1.5, min(yy, yp) - 1.5, xb + 1.5, max(yy, yp) + 1.5)
        m1(xb, yp - 1.5, X_PAD_R, yp + 1.5); pad(f"{nm}{i+1}", X_PAD_R, yp)
    return xp_vp, xp_vn
def laser_lock(x0, yr, YB, XP0=None):
    """Wavelength lock: 1 % of the reference light (straight guide at height yr), a ring with two buses, a diode on each, a heater on the ring, five pads at height YB."""
    LK = SPEC["lock"]
    rr, gr, gt, Lp = LK["radius"], LK["gap"], LK["tap_gap"], LK["tap_length"]; up = WG + gt
    dead = Guide("lock.end", x0, yr + up, 180).S(-8.0).F(3.0).end(); xb = x0 + Lp + R; yc = yr + up + R + 45.0
    rect("BOX", x0 - 45.0, yr - 1.5, x0 + Lp + 14.0, yr + 12.0); comps["lock_tap"] = "lock_tap"
    pin("lock_tap.i1", x0 - 45.2, yr); pin("lock_tap.o1", x0 + Lp + 14.2, yr)
    xr = xb + WG + gr + rr; xd = xr + rr + gr + WG; yb, yt = yc - rr - 2.5, yc + 13.0; XQ = xd + R + 40.0
    bus = Guide("lock.bus", x0, yr + up, 0).F(Lp).B(90).Y(yc + rr + 2.5).B(-90).X(XQ + LD).end()                      # tap, ring, through port
    top = math.acos(14.2 / R); pin("lock_tap.o2", x0 + Lp + 14.2, yr + up + R - R * math.sin(top))
    drop = Guide("lock.drop", xd, yt, 270).Y(yb).B(90).X(XQ + LD).end()                                               # light runs down here, against the ring's far side
    annulus = lambda r: gdstk.Polygon([(xr + r * math.cos(t), yc + r * math.sin(t)) for t in np.linspace(0, 2 * math.pi, 721)[:-1]])
    for q in gdstk.boolean(annulus(rr + WG / 2), annulus(rr - WG / 2), "not", precision=1e-4): poly("WG", q.points)
    rect("BOX", xb - 1.5, yc - rr - 1.5, xd + 1.5, yc + rr + 1.5); comps["lock_ring"] = "ring"
    pin("lock_ring.i1", xb, yc - rr - 1.7); pin("lock_ring.drop", xd, yc - rr - 1.7); pin("lock_ring.through", xb, yc + rr + 1.7)
    yd1, yd2 = drop.y, bus.y
    # heater over 300 degrees of the ring, contacts above it
    a0, a1 = math.radians(120.0), math.radians(420.0); arc = lambda r, u, v: [(xr + r * math.cos(t), yc + r * math.sin(t)) for t in np.linspace(u, v, 121)]
    poly("HTR", arc(rr + 1.5, a0, a1) + arc(rr - 1.5, a1, a0)); xh = (xr - rr / 2, xr + rr / 2); comps["lock.heater"] = "heater"
    lock = dict(ring=[xr, yc, rr], gap=gr, heater=[[x, yc + rr * math.sin(math.radians(60.0))] for x in xh], pds={})
    for nm, yd in (("drop", yd1), ("through", yd2)):
        rect("PD", XQ, yd - WD / 2, XQ + LD, yd + WD / 2); comps["lockpd." + nm] = "photodiode"; pin("lockpd." + nm, XQ - 0.3, yd)
        m1(XQ + 5, yd + WD / 2 - 0.5, XQ + LD, yd + WD / 2 + 2.5); m1(XQ + 5, yd - WD / 2 - 2.5, XQ + LD, yd - WD / 2 + 0.5); lock["pds"][nm] = [XQ, yd]
    XP0 = xb - 30.0 if XP0 is None else XP0; px = {n: XP0 + 80.0 * i for i, n in enumerate(("LH", "LHG", "LB", "LD", "LT"))}
    for n, x in px.items(): pad(n, x, YB)
    cy, ay = WD / 2 + 1, -WD / 2 - 1
    def drop_wire(name, x, ys, jog):
        for v in ys: via(x, v)
        m2(x - 2, jog - 2, x + 2, max(ys)); m2(min(x, px[name]) - 2, jog - 2, max(x, px[name]) + 2, jog + 2); m2(px[name] - 2, YB, px[name] + 2, jog + 2)
    yj = YB + 40.0
    drop_wire("LB", XQ + 20.0, [yd1 + cy, yd2 + cy], yj); drop_wire("LD", XQ + 80.0, [yd1 + ay], yj + 8.0); drop_wire("LT", XQ + 130.0, [yd2 + ay], yj + 16.0)
    yh2 = lock["heater"][0][1]                                                                                         # heater contacts: metal 1, then metal 2 outside the ring
    for (x, y), n, xv in zip(lock["heater"], ("LH", "LHG"), (xb - 16.0, xd + 12.0)):
        m1(x - 4, y - 4, x + 4, y + 4); m1(min(x, xv) - 2, y - 2, max(x, xv) + 2, y + 2)
        jog = yj + (24.0 if n == "LH" else 32.0); drop_wire(n, xv, [y], jog)
    return lock

# ---------------------------------------------------------------- crossings
def crossings(A, B):
    o = []; a, b = np.array(A.pts), np.array(B.pts)
    if a[:, 0].max() < b[:, 0].min() or b[:, 0].max() < a[:, 0].min() or a[:, 1].max() < b[:, 1].min() or b[:, 1].max() < a[:, 1].min(): return o
    e = b[1:] - b[:-1]; bxmin = np.minimum(b[:-1, 0], b[1:, 0]); bxmax = np.maximum(b[:-1, 0], b[1:, 0])
    bymin = np.minimum(b[:-1, 1], b[1:, 1]); bymax = np.maximum(b[:-1, 1], b[1:, 1])
    for (p, r) in zip(a[:-1], a[1:]):
        if max(p[0], r[0]) < b[:, 0].min() or min(p[0], r[0]) > b[:, 0].max(): continue
        m = (bxmax >= min(p[0], r[0])) & (bxmin <= max(p[0], r[0])) & (bymax >= min(p[1], r[1])) & (bymin <= max(p[1], r[1]))
        if not np.any(m): continue
        idx = np.nonzero(m)[0]; d = r - p; em = e[idx]; w = b[idx] - p; den = d[0] * em[:, 1] - d[1] * em[:, 0]
        with np.errstate(divide="ignore", invalid="ignore"): t = (w[:, 0] * em[:, 1] - w[:, 1] * em[:, 0]) / den; u = (w[:, 0] * d[1] - w[:, 1] * d[0]) / den
        for k in np.nonzero((abs(den) > 1e-12) & (t > 0) & (t < 1) & (u > 0) & (u < 1))[0]: o.append((p[0] + t[k] * d[0], p[1] + t[k] * d[1], abs(d @ em[k]) / np.linalg.norm(d) / np.linalg.norm(em[k])))
    return o
BENT = []                                                                                                              # crossings that a bend runs into
def straight(G, x, y):
    """Shortest length over which guide G runs straight on from the point (x, y), looking both ways."""
    q = np.array(G.pts); d = q[1:] - q[:-1]; n = np.linalg.norm(d, axis=1); keep = n > 1e-9; q = np.vstack([q[:-1][keep], q[-1]]); d = d[keep] / n[keep][:, None]; w = np.array([x, y]) - q[:-1]
    i = int(np.argmin(np.abs(w[:, 0] * d[:, 1] - w[:, 1] * d[:, 0]) + 1e3 * np.maximum(0, -(w * d).sum(1)) + 1e3 * np.maximum(0, (w * d).sum(1) - n[keep]))); a = b = i
    while a > 0 and d[a - 1] @ d[i] > 1 - 1e-9: a -= 1
    while b < len(d) - 1 and d[b + 1] @ d[i] > 1 - 1e-9: b += 1
    return min(math.hypot(*(q[a] - (x, y))), math.hypot(*(q[b + 1] - (x, y))))
def mark_crossings():
    """Finds all places where two guides cross, checks the right angle and draws the crossing."""
    xl, n = [], list(paths); wc, lb, lx = (P["crossing"][k] for k in ("centre", "box", "taper")); H = lb / 2 + lx
    prof = [(t, (wc + (WG - wc) * (1 - math.cos(math.pi * (t - lb / 2) / lx)) / 2) / 2) for t in np.linspace(lb / 2, H, 41)]
    hor = [(-t, w) for t, w in prof[::-1]] + prof; hor = hor + [(t, -w) for t, w in hor[::-1]]
    for i in range(len(n)):
        for j in range(i + 1, len(n)):
            for (x, y, c) in crossings(paths[n[i]], paths[n[j]]):
                assert c < 1e-6, (n[i], n[j], "do not cross at right angles", x, y); 
                room = min(straight(paths[n[i]], x, y), straight(paths[n[j]], x, y))
                if room < H - 1e-6: BENT.append((n[i], n[j])); print(f"WARNING: bend inside the crossing of {n[i]} and {n[j]} at {x:.1f}, {y:.1f}: straight for {room:.2f} um, needs {H:.2f}", file=sys.stderr)
                xl.append(dict(a=n[i], b=n[j], x=round(x, 3), y=round(y, 3)))
    for k, c in enumerate(xl):
        x, y = c["x"], c["y"]; poly("WG", [(x + u, y + v) for u, v in hor]); poly("WG", [(x + v, y + u) for u, v in hor]); rect("XING", x - H, y - H, x + H, y + H); comps[f"x{k+1}"] = "crossing"
    return xl

def write(prefix):
    """Merges the film and writes the GDS."""
    wgs = [p for p in cell.get_polygons() if (p.layer, p.datatype) == L["WG"]]; cell.filter([L["WG"]], True)
    for p in gdstk.boolean(wgs, [], "or", precision=1e-3, layer=1, datatype=0): cell.add(p)
    lib = gdstk.Library(unit=1e-6, precision=1e-9); lib.add(cell); os.makedirs(os.path.dirname(prefix), exist_ok=True); lib.write_gds(prefix + ".gds", max_points=8000)
