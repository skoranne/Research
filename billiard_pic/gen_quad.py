#!/usr/bin/env python3
"""Layout of the device key chip with four cavities, LaTeX/billiards_pic.tex:   python3 gen_quad.py [spec.json [out_prefix]]      -> out/quad.gds, .json, .toml

One laser, one ring, one set of ten receivers. Light from left to right:
  laser, tap -> 1x2 splitters in two steps -> for each cavity a 1x6 splitter and six phase shifters -> cavity -> ten readings
  readings of equal number of two cavities meet in a 2x2 coupler, whose second output ends in the oxide; two steps, 30 couplers, 45 crossings per step and pair
  ten receivers, reference light from the right as in gen_billiard.py
All cavities stay lit. Only the phases of one cavity change while it is read, so the light of the others is a constant that the seven phase patterns cancel (billiard_quad.jl).
The guides are not of equal length: phases of rows and columns are fitted, and the laser is held to a few MHz."""
from layout_lib import *

PRE = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "out", "quad"); cell.name = "billiard_quad"
NC, BLOCK, FP, RP = 4, 640.0, 100.0, 40.0                                         # cavities; pitch of the blocks, of the phase shifters, of the readings in a bundle
YC = [BLOCK * ((NC - 1) / 2 - c) for c in range(NC)]; C = [f"c{c+1}." for c in range(NC)]
order = ["R4b", "R4a", "R3b", "R3a", "R2b", "R1b", "R1a", "R0b", "R0a", "R5b"]; feeds = ["F2", "F3", "F4", "F5", "F0", "F1"]; nets = []; heaters = {}
XS1, XS0 = -245.0, -745.0; xp = XS0 - 60.0; q6 = P["split6"]; XS6 = xp - 45.0 - q6["L"] - 2 * LT; q2 = P["split2"]; X2 = XS6 - 55.0 - q2["L"] - 2 * LT; X1 = X2 - 55.0 - q2["L"] - 2 * LT

# ---------------------------------------------------------------- blocks: cavity, oven, feeds with phase shifters, ten readings as a bundle
bundle = []; ovens = []
for c, oy in enumerate(YC):
    G = cavity(0.0, oy, C[c]); q = oven(0.0, oy, C[c]); ovens.append([0.0, oy, q[0], q[1], f"CH{c+1}", "CHG"])
    G["R3a"].J(22 + G["R3a"].x).Y(oy + 140).B(-90); G["R3b"].J(42 + G["R3b"].x).Y(oy + 160).B(-90); G["R4a"].B(30).X(-70).B(-90).Y(oy + 180).B(-90); G["R4b"].B(30).X(-90).B(-90).Y(oy + 200).B(-90)
    G["R2b"].B(-30).J(55 - (G["R2b"].y - oy)); G["R1a"].B(30); G["R1b"].B(30)
    G["R0a"].J(15 - G["R0a"].x).Y(oy - 160).B(90); G["R0b"].J(35 - G["R0b"].x).Y(oy - 140).B(90); G["R5b"].B(-30).X(-70).B(90).Y(oy - 180).B(90)
    turn = dict(R1a=75, R1b=120, R2b=165, R3a=210, R3b=255, R4a=300, R4b=345, R0b=130, R0a=175, R5b=220)          # the inner readings move to their row first
    for i, n in enumerate(order): y = oy + RP * (4.5 - i); G[n].X(turn[n]).J(y - G[n].y).X(395.0)
    bundle.append([G[n] for n in order])
    G["F2"].B(-30).X(80).B(90).Y(oy + 105).B(90); G["F3"].Y(oy + 70).B(90); G["F4"].B(30).J(-(55 - (G["F4"].y - oy))); G["F5"].B(-30); G["F0"].Y(oy - 70).B(-90); G["F1"].F(32).B(-60).Y(oy - 105).B(-90)
    _, so = mmi(C[c] + "split6", "split6", XS6, oy)
    for k, n in enumerate(feeds):
        y = oy + FP * (2.5 - k); m = [0, 1, 2, 2, 1, 0][k]; G[n].X(-125 - 15 * m).J(-(y - G[n].y)).X(xp + 14.0 * m).J(-(so[k][1] - y)).X(so[k][0]).end()
        heater("phase." + C[c] + n, XS0, XS1, y); heaters["phase." + C[c] + n] = [XS0, XS1, y, f"H{c+1}{n}", "HG"]; nets.append([f"{C[c]}split6.o{k+1}", C[c] + "cavity." + n])

# ---------------------------------------------------------------- merging of two bundles, reading by reading
kq = P["coupler"]; LC = kq["L"] + 2 * LT; IN = kq["ins"][1]; DX = 30.0
def merge(tag, A, B, x0, up, na, nb):
    """Bundles `A` (above) and `B`. `up`: B rises to the rows of A, else A sinks to those of B. Returns the bundle that goes on; `na`, `nb` name the net at the upper and the lower input."""
    out = []; keep, move = (A, B) if up else (B, A); s = 1 if up else -1
    for r in range(10):
        x = x0 + DX * (r if up else 9 - r); y = keep[r].y; n = f"{tag}.{r+1}"
        move[r].X(x - R).B(90 * s).Y(y - s * (R + IN)).B(-90 * s).X(x + R + 4.0).end(); keep[r].X(x - 20.0).S(s * IN).X(x + R + 4.0).end()
        _, o = mmi(n, "coupler", x + R + 4.0, y); g = Guide(n, *o[0], 0).S(-IN); d = Guide("end." + n, *o[1], 0).S(-8.0).F(3.0).end()
        pin("end." + n, d.x - 1.0, d.y); nets.extend([[na(r), n + ".i1"], [nb(r), n + ".i2"], [n + ".o2", "end." + n]]); out.append(g)
    x1 = x0 + 9 * DX + R + 4.0 + LC + 12.0
    return [g.X(x1) for g in out], x1
cav = lambda c: lambda r: C[c] + "cavity." + order[r]
A, x1 = merge("m12", bundle[0], bundle[1], 425.0, False, cav(0), cav(1)); B, x1 = merge("m34", bundle[2], bundle[3], 425.0, True, cav(2), cav(3))
F, x1 = merge("m", A, B, x1 + 50.0, True, lambda r: f"m12.{r+1}.o1", lambda r: f"m34.{r+1}.o1")

# ---------------------------------------------------------------- receivers
q = P["hybrid"]; sig, ref = min(q["ins"]), max(q["ins"]); ROW = [YC[1] + 140.0 * (4.5 - i) for i in range(10)]; XH = round(x1 + 5 * 22.0 + 2 * R + 60.0, 1)
for i, y in enumerate(ROW): m = min(i, 9 - i); F[i].X(x1 + 10.0 + 22.0 * m).J(y + sig - F[i].y).X(XH).end(); nets.append([f"m.{i+1}.o1", f"hyb{i+1}.i2"])
XR = round(XH + q["L"] + 2 * LT + LD + 240.0 + 4.0 * R, 1); YR = ROW[4] + ref + 2 * R - 60.0; _, ro = mmi("split10", "split10", XR, YR, -1); X_PAD_R = round(XR + 120.0, 1)
for i, y in enumerate(ROW):
    g = Guide(f"L{i+1}", *ro[i], 180); g.X(XR - 135 - 12 * min(i, 9 - i)).J(-(y + ref + 2 * R - g.y)).X(XH - 12.0).B(90).B(90).X(XH).end(); rails = receiver(i, XH, y, X_PAD_R)
    nets += [[f"split10.o{i+1}", f"hyb{i+1}.i1"]] + [[f"hyb{i+1}.o{k+1}", f"pd{i+1}.{k+1}"] for k in range(4)]

# ---------------------------------------------------------------- laser, tap, distribution to the four blocks, reference
XE = round(X1 - 160.0, 1); YT = round(YC[-1] - 2.5 * FP - 130.0, 1); ti, to = mmi("tap_in", "split2", XE + 90, YT); arm = 260.0; comps["laser"] = "laser"
poly("WG", [(XE, YT - 0.1), (XE, YT + 0.1), (XE + 80, YT + WG / 2), (XE + 80, YT - WG / 2)]); Guide("laser", XE + 80, YT, 0).X(ti[0][0]).end(); pin("laser", XE + 60, YT)
xc = to[0][0] + arm + 80; ci, co = mmi("tap_out", "coupler", xc, YT); sl = lambda d: 2 * R * math.sin(math.acos(max(-1.0, 1 - abs(d) / (2 * R))))
def build_arm(name, p0, p1, s, exc): d = (p0[1] - p1[1]) + s * exc; return Guide(name, *p0, 0).S(s * exc).X(xc - sl(d)).S(-d).X(xc)
a1 = build_arm("arm1", to[0], ci[0], 1, 20.0).end(); lo, hi = 20.0, 25.0
for _ in range(48): mid = 0.5 * (lo + hi); lo, hi = (mid, hi) if build_arm("arm2", to[1], ci[1], -1, mid).len - a1.len < TAP_OFFSET else (lo, mid)
a2 = build_arm("arm2", to[1], ci[1], -1, lo).end(); yh = to[0][1] + 20.0; heater("tap", to[0][0] + 50, xc - 50, yh); heaters["tap"] = [to[0][0] + 50, xc - 50, yh, "HT", "HTG"]
Guide("signal", *co[0], 0).F(30).B(90).Y(YT + 75.0).B(90).X(XE + 50).B(-90).Y(-R).B(-90).X(X1).end(); _, o1 = mmi("split_a", "split2", X1, 0.0)
nets += [["laser", "tap_in.i1"], ["tap_in.o1", "tap_out.i1"], ["tap_in.o2", "tap_out.i2"], ["tap_out.o1", "split_a.i1"], ["tap_out.o2", "lock_tap.i1"], ["lock_tap.o1", "split10.i1"], ["lock_tap.o2", "lock_ring.i1"], ["lock_ring.through", "lockpd.through"], ["lock_ring.drop", "lockpd.drop"]]
for h in range(2):
    ym = (YC[2 * h] + YC[2 * h + 1]) / 2; n = "split_" + "bc"[h]; Guide(n, *o1[h], 0).F(5.0).J(ym - o1[h][1]).X(X2).end(); _, o2 = mmi(n, "split2", X2, ym); nets.append([f"split_a.o{h+1}", n + ".i1"])
    for k in range(2): c = 2 * h + k; Guide(C[c] + "in", *o2[k], 0).F(5.0).J(YC[c] - o2[k][1]).X(XS6).end(); nets.append([f"{n}.o{k+1}", C[c] + "split6.i1"])
yr = round(YT - 100.0, 1); g_ref = Guide("reference", *co[1], 0).F(60).B(-90).Y(yr + R).B(90); yr = g_ref.y; g_ref.X(XR + 30).B(90).Y(YR - R).B(90).X(XR).end()

# ---------------------------------------------------------------- metal: bias rails, lock, ovens, 24 phase shifters to two rows of pads at the top, tap
YB = round(yr - 100.0, 1); lock = laser_lock(60.0, yr, YB); lock["ovens"] = ovens
for nm, x, dx in (("VP", rails[0], -60.0), ("VN", rails[1], 120.0)): m2(x - 5, YB, x + 5, ROW[0] + 34); m2(min(x - 5, x + dx), YB - 3, max(x + 5, x + dx), YB + 3); pad(nm, x + dx, YB)
Y0 = YC[0] + 2.5 * FP + 40.0; src = [(XS0 - 20.0 - 14.0 * k, y, p) for k, (_, _, y, p, g) in enumerate([v for k, v in heaters.items() if k != "tap"])]; src.sort(); slot = [src[0][0] - 105.0 + 38.0 * i for i in range(len(src))]
left = [i for i in range(len(src)) if slot[i] < src[i][0]]; right = [i for i in range(len(src)) if slot[i] >= src[i][0]][::-1]; jog = {i: Y0 + 10.0 * k for w in (left, right) for k, i in enumerate(w)}; YP = max(jog.values()) + 45.0; YTOP = YP + 75.0
for i, (x, y, p) in enumerate(src): yj, xs = jog[i], slot[i]; m1(x - 6, y - 3, XS0, y + 3); via2x2(x, y); m2(x - 3, y, x + 3, yj + 3); m2(min(x, xs) - 3, yj - 3, max(x, xs) + 3, yj + 3); yp = (YP, YTOP)[i % 2]; m2(xs - 3, yj - 3, xs + 3, yp); pad(p, xs, yp)
for n, h in heaters.items(): n == "tap" or via2x2(XS1, h[2])
m2(XS1 - 16, YC[-1] - 2.5 * FP - 6, XS1 + 16, YTOP); pad("HG", XS1, YTOP)
for c, (x, y, h, _, p, _) in enumerate(ovens): xv = 80.0 + 50.0 * c; yp = (YTOP, YP)[c % 2]; m2(x - 16, y + h - 3, xv + 16, y + h + 9); m2(xv - 16, y + h - 3, xv + 16, yp); pad(p, xv, yp)
m2(-126.0, YB, -94.0, YC[0] - ovens[0][2] + 3); pad("CHG", -110.0, YB)
for x, y, h, *_ in ovens: m2(-126.0, y - h - 9, x + 16, y - h + 3)
for nm, x in (("HT", to[0][0] + 50), ("HTG", xc - 50)): via2x2(x, yh); m2(x - 4, YB, x + 4, yh); pad(nm, x, YB)

xl = mark_crossings(); assert not BENT; DIE = (XE, YB - 50, X_PAD_R + 55.0, YTOP + 50); rect("DIE", *DIE); write(PRE)
cnt = {}
for v in comps.values(): cnt[v] = cnt.get(v, 0) + 1
ln = {k: dict(length=round(g.len, 2), bends=round(g.bend / (math.pi / 2), 2), crossings=sum(k in (c["a"], c["b"]) for c in xl)) for k, g in paths.items()}
info = dict(format="billiard-pic-layout/3", cavities=NC, die_mm=[round((DIE[2] - DIE[0]) / 1e3, 3), round((DIE[3] - DIE[1]) / 1e3, 3)], area_mm2=round((DIE[2] - DIE[0]) * (DIE[3] - DIE[1]) / 1e6, 3), counts=cnt, pads=sum(p.startswith("pad.") for p in pins),
            pd_width=WD, pd_length=LD, guide_width=WG, heaters=heaters, lock=lock, rows=order, feeds=feeds, block=BLOCK, nets=nets, pins=pins, crossings=xl, paths=ln, tap_offset_um=round(a2.len - a1.len, 4))
json.dump(info, open(PRE + ".json", "w"), indent=1)
with open(PRE + ".toml", "w") as f:
    for k in ("area_mm2", "die_mm", "pads", "rows", "feeds", "cavities", "block"): f.write(f"{k} = {json.dumps(info[k])}\n")
    f.write("crossings = " + json.dumps([[c["a"], c["b"]] for c in xl]) + "\n" + "".join(f"[paths.\"{k}\"]\n" + "".join(f"{a} = {b}\n" for a, b in v.items()) for k, v in ln.items()))
print(f"{info['die_mm'][0]} x {info['die_mm'][1]} mm ({info['area_mm2']} mm^2), {len(xl)} crossings, {info['pads']} pads, {len(nets)} optical nets, {cnt}")
