#!/usr/bin/env python3
"""Layout of the photonic random number source of LaTeX/billiards_pic.tex:   python3 gen_billiard.py [spec.json [out_prefix]]

Python only because the GDS library (gdstk) has no Julia version. All sizes come from spec.json, which julia/MetaFD/scripts/98_billiard_pic.jl (section spec) writes from the
simulated parts (or spec_1550.json for the foundry 1550 nm 0.8 um SiN + bare Al variant). Output: <prefix>.gds, <prefix>.json, <prefix>.toml.

Fabrication-hardened floor plan, light from left to right:
  - Laser edge coupler -> passive-off MZI tap (arm2 longer by lambda/(4 n_eff) so unpowered resting state sends 0% to challenge, 100% to LO)
  - 1x6 MMI splitter -> path-length-matched challenge guides -> six thermally-isolated phase shifters (air trenches TRENCH flanking heaters, 32 um wide M2 ground bus HG with 2x2 via arrays)
  - Hexagonal Sinai cavity (bare Al at 1550 nm or 5 nm ALD Al2O3/Cu at 940 nm) -> ten path-length-matched reading guides -> ten 90-deg hybrids -> 40 photodiodes
  - Reference light runs along bottom to 1x10 splitter on the right and enters every hybrid via path-length-matched LO arms (matching both all 10 LOs and signal-to-LO external path).
"""
import json, math, os, sys
import gdstk
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = json.load(open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "spec.json")))
PRE = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "out", "billiard")
L = dict(WG=(1, 0), BOX=(1, 20), XING=(1, 30), CU=(5, 0), HTR=(10, 0), M1=(11, 0), V1=(12, 0),
         M2=(13, 0), PAD=(14, 0), TRENCH=(15, 0), PD=(30, 0), PIN=(63, 0), DIE=(99, 0))
R, WG, WA, LT = (SPEC["guide"][k] for k in ("bend_radius", "width", "access_width", "taper"))
TAP_OFFSET = float(SPEC["guide"].get("tap_offset_um", 0.1371))
P = SPEC["parts"]; CAV = SPEC["cavity"]
cell = gdstk.Cell("billiard_rng"); paths = {}; pins = {}; comps = {}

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

# ---------------------------------------------------------------- cavity: hexagon with disc, metal walls with openings
a, rd, tm, pw = CAV["side"], CAV["disc"], CAV["wall"], CAV["port"]
S_A = max(0.0, a - 30.0); S_R = max(0.0, R - 20.0); S_CAV = S_A + 2.0 * S_R
V = [tuple(a * c for c in v) for v in CAV["vertices"]]; ang = np.linspace(0, 2 * math.pi, 721)[:-1]; circ = lambda r: gdstk.Polygon([(r * math.cos(t), r * math.sin(t)) for t in ang])
hexa = gdstk.Polygon(V); rim = gdstk.offset(hexa, tm, join="miter", tolerance=4); gates = []
for q in CAV["ports"]:
    c, s = math.cos(math.radians(q["normal"])), math.sin(math.radians(q["normal"])); x, y = a * q["x"], a * q["y"]
    gates.append(gdstk.Polygon([(x + u * c - v * s, y + u * s + v * c) for u, v in ((-0.02, -pw / 2), (tm, -pw / 2), (tm + CAV["taper"], -WG / 2), (tm + CAV["taper"], WG / 2), (tm, pw / 2), (-0.02, pw / 2))]))
film = gdstk.boolean(gdstk.boolean(hexa, circ(rd), "not"), gates, "or", precision=1e-4); wall = gdstk.boolean(gdstk.boolean(rim, hexa, "not"), gates, "not", precision=1e-4) + gdstk.boolean(circ(rd), circ(rd - tm), "not")
for p in film: poly("WG", p.points)
for p in wall: poly("CU", p.points)
comps["cavity"] = "cavity"; bx = [q.points for q in gdstk.offset(hexa, tm + 0.3, join="miter", tolerance=4)][0]; poly("BOX", bx); G = {}
for q in CAV["ports"]:
    c, s = math.cos(math.radians(q["normal"])), math.sin(math.radians(q["normal"])); x, y = a * q["x"] + tm * c, a * q["y"] + tm * s
    pin("cavity." + q["name"], x + 0.6 * c, y + 0.6 * s); G[q["name"]] = Guide(q["name"], x + CAV["taper"] * c, y + CAV["taper"] * s, q["normal"]).F(2.0)

# ---------------------------------------------------------------- the ten readings (path-length matched) to rows of hybrids on the right
PITCH = max(140.0, 6.0 * R + 20.0)
ROW = [4.5 * PITCH - PITCH * i for i in range(10)]
order = ["R4b", "R4a", "R3b", "R3a", "R2b", "R1b", "R1a", "R0b", "R0a", "R5b"]
q = P["hybrid"]; sig = min(q["ins"]); ref = max(q["ins"])
if S_A > 0: G["R3a"].F(10.0)
G["R3a"].J(22 + S_CAV + G["R3a"].x).Y(140 + S_CAV + 2.0 * S_R).B(-90)
G["R3b"].J(42 + S_CAV + G["R3b"].x).Y(160 + S_CAV + 3.0 * S_R).B(-90)
G["R4a"].B(30).X(-70 - S_CAV).B(-90).Y(180 + S_CAV + 4.0 * S_R).B(-90)
G["R4b"].B(30).X(-90 - S_CAV).B(-90).Y(200 + S_CAV + 5.0 * S_R).B(-90)
G["R2b"].B(-30).J(55 + S_A - G["R2b"].y)
G["R1a"].B(30); G["R1b"].B(30)
G["R0a"].J(15 + S_CAV - G["R0a"].x).Y(-160 - S_CAV - 3.0 * S_R).B(90)
G["R0b"].J(35 + S_CAV - G["R0b"].x).Y(-140 - S_CAV - 2.0 * S_R).B(90)
G["R5b"].B(-30).X(-70 - S_CAV).B(90).Y(-180 - S_CAV - 4.0 * S_R).B(90)
XF = {k: v + S_CAV + 2.0 * S_R for k, v in dict(R4b=130, R4a=150, R3b=170, R3a=190, R2b=190, R1b=190, R1a=170, R0b=150, R0a=130, R5b=110).items()}
x_r0 = max(XF.values()) + 2.0 * R + 15.0
for n, y in zip(order, ROW): G[n].X(XF[n]).J(y + sig - G[n].y).X(x_r0)
target_R_base = max(G[n].len for n in order)
max_dR = max(target_R_base - G[n].len for n in order)
XH = round(x_r0 + max(10.0 * R, 0.5 * max_dR + 6.0 * R + 30.0), 1)
for n in order:
    G[n].delay(target_R_base - G[n].len, -1).X(XH).end()
L_READ = paths[order[0]].len

# ---------------------------------------------------------------- the six challenge guides (path-length matched) to thermally isolated phase shifters
G["F2"].B(-30).X(80 + S_CAV).B(90).Y(105 + S_CAV + S_R).B(90)
G["F3"].Y(70 + S_A + S_R).B(90)
G["F4"].B(30).J(-(55 + S_A - G["F4"].y))
G["F5"].B(-30)
G["F0"].Y(-70 - S_A - S_R).B(-90)
G["F1"].F(32 + 0.8 * S_A).B(-60).Y(-105 - S_CAV - S_R).B(-90)
feeds = ["F2", "F3", "F4", "F5", "F0", "F1"]
FPITCH = max(100.0, 4.0 * R + 20.0)
YS = [2.5 * FPITCH - FPITCH * k for k in range(6)]
x_fjog = [-125 - S_CAV - 3.0 * S_R - 15 * [0, 1, 2, 2, 1, 0][k] for k in range(6)]
XS1 = round(min(x_fjog) - 2.0 * R - 50.0, 1)
XS0 = XS1 - 500.0
# Route feeds through heaters to XS0 - 20, then add path-matching trombones in [X_S6_END, XS0 - 20]
x_f0 = XS0 - 25.0
for k, (n, y) in enumerate(zip(feeds, YS)):
    G[n].X(x_fjog[k]).J(-(y - G[n].y)).X(x_f0)
    heater("phase." + n, XS0, XS1, y)
# Compute trial lengths to split6 outputs first to determine exact trombone delays
X_S6_PRE = round(x_f0 - 460.0 - 4.0 * R, 1)
XS6 = round(X_S6_PRE - 110.0 - 2.0 * R - P["split6"]["L"] - 2.0 * LT, 1)
_, so = mmi("split6", "split6", XS6, 0.0)
f_len0 = []
for k, (n, y) in enumerate(zip(feeds, YS)):
    st = 14.0 * [0, 1, 2, 2, 1, 0][k]
    t = G[n].copy().X(X_S6_PRE + st).J(-(so[k][1] - y) if abs(so[k][1] - y) > 1e-9 else 0).X(so[k][0])
    f_len0.append(t.len)
target_F = max(f_len0)
for k, (n, y) in enumerate(zip(feeds, YS)):
    st = 14.0 * [0, 1, 2, 2, 1, 0][k]
    G[n].delay(target_F - f_len0[k], +1).X(X_S6_PRE + st).J(-(so[k][1] - y) if abs(so[k][1] - y) > 1e-9 else 0).X(so[k][0]).end()
L_FEED = paths[feeds[0]].len

# ---------------------------------------------------------------- laser input, passive-off MZI tap (arm2 = arm1 + tap_offset), signal & reference
XE = round(XS6 - 160.0, 1)
YT = round(min(YS) - 4.0 * R - 130.0, 1)
ti, to = mmi("tap_in", "split2", XE + 90, YT)
arm = 260.0
poly("WG", [(XE, YT - 0.1), (XE, YT + 0.1), (XE + 80, YT + WG / 2), (XE + 80, YT - WG / 2)])
Guide("laser", XE + 80, YT, 0).X(ti[0][0]).end(); pin("laser", XE + 60, YT)
xc = to[0][0] + arm + 80 + max(0.0, R - 20.0) * 4.0
ci, co = mmi("tap_out", "coupler", xc, YT)
sl = lambda d: 2 * R * math.sin(math.acos(max(-1.0, 1 - abs(d) / (2 * R))))
def build_arm(name, p0, p1, s, exc):
    d = (p0[1] - p1[1]) + s * exc
    return Guide(name, *p0, 0).S(s * exc).X(xc - sl(d)).S(-d).X(xc)
g_arm1 = build_arm("arm1", to[0], ci[0], 1, 20.0); g_arm1.end()
lo, hi = 20.0, min(2.0 * R - 2.0, 20.0 + 5.0)
for _ in range(48):
    mid = 0.5 * (lo + hi)
    if build_arm("arm2", to[1], ci[1], -1, mid).len - g_arm1.len < TAP_OFFSET: lo = mid
    else: hi = mid
g_arm2 = build_arm("arm2", to[1], ci[1], -1, 0.5 * (lo + hi)); g_arm2.end()
yh = to[0][1] + 20.0; heater("tap", to[0][0] + 50, xc - 50, yh); comps["laser"] = "laser"
Y_SIG = round(min(YS) - 4.0 * R - 35.0, 1)
g_sig_base = Guide("signal", *co[0], 0).F(30).B(90).Y(Y_SIG).B(90).X(XE + 50).B(-90).Y(-R).B(-90).X(XS6)
L_SIG_BASE = g_sig_base.len + L_FEED + L_READ

# ---------------------------------------------------------------- hybrids, photodiodes, path-matched reference & LO arms
LD = P["photodiode"]["length"]; WD = P["photodiode"]["width"]
hyb_w = P["hybrid"]["L"] + 2.0 * LT
XR = round(XH + hyb_w + LD + 240.0 + 4.0 * R, 1)
YR = ROW[4] + ref + 2.0 * R - 60.0
_, ro = mmi("split10", "split10", XR, YR, -1)
lo_base = []
for i, y in enumerate(ROW):
    st = [0, 1, 2, 3, 4, 4, 3, 2, 1, 0][i]
    g = Guide(f"L{i+1}", *ro[i], 180); d = y + ref + 2 * R - g.y
    g.X(XR - 135 - 12 * st - max(0.0, R - 20.0) * 2.0).J(-d).X(XH - 12).B(90).B(90).X(XH)
    lo_base.append(g.len)
target_LO = max(lo_base)
def build_ref(y_ref):
    return Guide("reference", *co[1], 0).F(60).B(-90).Y(y_ref).B(90).X(XR + 30).B(90).Y(YR - R).B(90).X(XR)
y_ref_min = round(min(ROW[-1] - 4.0 * R - 40.0, YT - 2.0 * R - 60.0), 1)
L_ref_0 = build_ref(y_ref_min).len
if L_ref_0 + target_LO <= L_SIG_BASE:
    y_ref = y_ref_min - 0.5 * (L_SIG_BASE - (L_ref_0 + target_LO))
    g_sig_base.end()
    g_ref = build_ref(y_ref).end()
else:
    y_ref = y_ref_min
    g_ref = build_ref(y_ref).end()
    extra = (g_ref.len + target_LO) - L_SIG_BASE
    # Lengthen signal horizontally by pushing its left loop slightly or adding an exact trombone on Y_SIG (clear of all feeds & tap!)
    g_sig2 = Guide("signal", *co[0], 0).F(30).B(90).Y(Y_SIG).B(90).delay(extra, -1).X(XE + 50).B(-90).Y(-R).B(-90).X(XS6)
    g_sig2.end()
L_LO_TARGET = target_LO

YD = [24.0, 8.0, -8.0, -24.0]
X_PAD_R = round(XR + 120.0, 1)
for i, (n, y) in enumerate(zip(order, ROW)):
    h = f"hyb{i+1}"; hi, ho = mmi(h, "hybrid", XH, y)
    st = [0, 1, 2, 3, 4, 4, 3, 2, 1, 0][i]
    dx_u = 0.5 * max(0.0, L_LO_TARGET - lo_base[i])
    x_u = XH - 12.0 - dx_u
    g = Guide(f"L{i+1}", *ro[i], 180); d = y + ref + 2 * R - g.y
    g.X(XR - 135 - 12 * st - max(0.0, R - 20.0) * 2.0).J(-d).X(x_u).B(90).B(90).X(XH).end()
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

YB = round(min(y_ref - 80.0, ROW[-1] - 110.0), 1)
YTOP = round(ROW[0] + 150.0, 1)
# Widened electromigration-safe photodiode bias rails (12 um M2, 8 um gap when LD >= 120, else 6 um M2)
pw_rail = 5.0 if LD >= 120.0 else 3.0
for nm, x in (("VP", xp_vp), ("VN", xp_vn)): m2(x - pw_rail, YB, x + pw_rail, ROW[0] + 34)
m2(xp_vp - 60, YB - 3, xp_vp + pw_rail, YB + 3); pad("VP", xp_vp - 60, YB)
m2(xp_vn - pw_rail, YB - 3, xp_vn + 100, YB + 3); pad("VN", xp_vn + 120, YB)
# Heater drive routing with 2x2 via arrays and 32 um wide M2 common ground bus HG
for k, (n, y) in enumerate(zip(feeds, YS)):
    x = XS0 - 20 - 16 * k; m1(x - 6, y - 3, XS0, y + 3); via2x2(x, y)
    xp = XS0 - 240 + 80 * (5 - k); yj = ROW[0] + 45 + 12 * min(k, 5 - k)
    m2(x - 3, y, x + 3, yj); m2(min(x, xp) - 3, yj - 3, max(x, xp) + 3, yj + 3); m2(xp - 3, yj, xp + 3, YTOP)
    pad("H" + n, xp, YTOP); via2x2(XS1, y)
m2(XS1 - 16, YS[-1] - 6, XS1 + 16, YTOP); pad("HG", XS1, YTOP)
for nm, x in (("HT", to[0][0] + 50), ("HTG", xc - 50)): via2x2(x, yh); m2(x - 4, YB, x + 4, yh); pad(nm, x, YB)

# ---------------------------------------------------------------- wavelength lock: 1 % of the reference light, a ring with two buses, a diode on each, a heater on the ring
LK = SPEC.get("lock"); lock = None
if LK:
    rr, gr, gt, Lp = LK["radius"], LK["gap"], LK["tap_gap"], LK["tap_length"]; x0 = round(g_ref.pts[0][0] + 60.0 + R + 190.0, 1); up = WG + gt; yr = min(p[1] for p in g_ref.pts)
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
    XP0 = xb - 30.0; px = {n: XP0 + 80.0 * i for i, n in enumerate(("LH", "LHG", "LB", "LD", "LT"))}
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

    # oven: a heater sheet over the cavity between two bars of metal 1; the current runs from top to bottom
    q = LK["oven"] / 2; rect("HTR", -q, -q, q, q); comps["oven"] = "oven"; lock["oven"] = [q, q + 2.0]
    for sg, n, ye in ((1, "CH", YTOP), (-1, "CHG", YB)):
        m1(-q, sg * (q - 3.0), q, sg * (q + 9.0)); [via2x2(x, sg * (q + 3.0)) for x in (-24.0, -8.0, 8.0, 24.0)]; m2(-30.0, sg * (q - 3.0), 30.0, sg * (q + 9.0)); m2(-16.0, sg * q, 16.0, ye); pad(n, 0.0, ye)

# ---------------------------------------------------------------- crossings: challenge guides over reading guides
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
xl, n = [], list(paths); wc, lb, lx = (P["crossing"][k] for k in ("centre", "box", "taper")); H = lb / 2 + lx
prof = [(t, (wc + (WG - wc) * (1 - math.cos(math.pi * (t - lb / 2) / lx)) / 2) / 2) for t in np.linspace(lb / 2, H, 41)]
hor = [(-t, w) for t, w in prof[::-1]] + prof; hor = hor + [(t, -w) for t, w in hor[::-1]]
for i in range(len(n)):
    for j in range(i + 1, len(n)):
        for (x, y, c) in crossings(paths[n[i]], paths[n[j]]):
            assert c < 1e-6, (n[i], n[j], "do not cross at right angles", x, y); xl.append(dict(a=n[i], b=n[j], x=round(x, 3), y=round(y, 3)))
for k, c in enumerate(xl):
    x, y = c["x"], c["y"]; poly("WG", [(x + u, y + v) for u, v in hor]); poly("WG", [(x + v, y + u) for u, v in hor]); rect("XING", x - H, y - H, x + H, y + H); comps[f"x{k+1}"] = "crossing"

DIE = (XE, YB - 50, X_PAD_R + 55.0, YTOP + 50); rect("DIE", *DIE)
nets = [["laser", "tap_in.i1"], ["tap_in.o1", "tap_out.i1"], ["tap_in.o2", "tap_out.i2"], ["tap_out.o1", "split6.i1"], ["tap_out.o2", "split10.i1"]] + [[f"split6.o{k+1}", "cavity." + f] for k, f in enumerate(feeds)]
hy = lambda i, k: f"hyb{i+1}.i{k}"; nets += [["cavity." + n, hy(i, 2)] for i, n in enumerate(order)] + [[f"split10.o{i+1}", hy(i, 1)] for i in range(10)] + [[f"hyb{i+1}.o{k+1}", f"pd{i+1}.{k+1}"] for i in range(10) for k in range(4)]
if lock:
    nets = [n for n in nets if n != ["tap_out.o2", "split10.i1"]] + [["tap_out.o2", "lock_tap.i1"], ["lock_tap.o1", "split10.i1"], ["lock_tap.o2", "lock_ring.i1"], ["lock_ring.through", "lockpd.through"], ["lock_ring.drop", "lockpd.drop"]]
wgs = [p for p in cell.get_polygons() if (p.layer, p.datatype) == L["WG"]]; cell.filter([L["WG"]], True)
for p in gdstk.boolean(wgs, [], "or", precision=1e-3, layer=1, datatype=0): cell.add(p)
lib = gdstk.Library(unit=1e-6, precision=1e-9); lib.add(cell); os.makedirs(os.path.dirname(PRE), exist_ok=True); lib.write_gds(PRE + ".gds", max_points=8000)

cnt = {}
for v in comps.values(): cnt[v] = cnt.get(v, 0) + 1
f_lens = [paths[k].len for k in feeds]; r_lens = [paths[k].len for k in order]; lo_lens = [paths[f"L{i+1}"].len for i in range(10)]
match_info = dict(
    feed_spread_um=round(max(f_lens) - min(f_lens), 3),
    read_spread_um=round(max(r_lens) - min(r_lens), 3),
    lo_spread_um=round(max(lo_lens) - min(lo_lens), 3),
    sig_lo_mismatch_um=round(abs((paths["signal"].len + np.mean(f_lens) + np.mean(r_lens)) - (paths["reference"].len + np.mean(lo_lens))), 3),
    tap_offset_um=round(paths["arm2"].len - paths["arm1"].len, 4),
    hg_width_um=32.0,
)
info = dict(format="billiard-pic-layout/2", die_mm=[round((DIE[2] - DIE[0]) / 1e3, 3), round((DIE[3] - DIE[1]) / 1e3, 3)],
            area_mm2=round((DIE[2] - DIE[0]) * (DIE[3] - DIE[1]) / 1e6, 3), counts=cnt,
            pads=sum(p.startswith("pad.") for p in pins), pd_width=WD, pd_length=LD, guide_width=WG,
            heaters={**{f"phase.{n}": (XS0, XS1, y, "H" + n, "HG") for n, y in zip(feeds, YS)}, "tap": (to[0][0] + 50, xc - 50, yh, "HT", "HTG")},
            lock=lock, rows=order, feeds=feeds, matching=match_info, nets=nets, pins=pins, crossings=xl,
            paths={k: dict(length=round(g.len, 2), bends=round(g.bend / (math.pi / 2), 2), crossings=sum(k in (c["a"], c["b"]) for c in xl)) for k, g in paths.items()})
json.dump(info, open(PRE + ".json", "w"), indent=1)
with open(PRE + ".toml", "w") as f:
    for k in ("area_mm2", "die_mm", "pads", "rows", "feeds"): f.write(f"{k} = {json.dumps(info[k])}\n")
    f.write("crossings = " + json.dumps([[c["a"], c["b"]] for c in xl]) + "\n")
    f.write("[matching]\n" + "".join(f"{a} = {b}\n" for a, b in match_info.items()))
    f.write("".join(f"[paths.\"{k}\"]\n" + "".join(f"{a} = {b}\n" for a, b in v.items()) for k, v in info["paths"].items()))
print(f"{info['die_mm'][0]} x {info['die_mm'][1]} mm ({info['area_mm2']} mm^2), {len(xl)} crossings, {info['pads']} pads, match={match_info}")
