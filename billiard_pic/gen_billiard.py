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
from layout_lib import *

PRE = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "out", "billiard"); cell.name = "billiard_rng"

# ---------------------------------------------------------------- cavity
G = cavity()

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

X_PAD_R = round(XR + 120.0, 1)
for i, (n, y) in enumerate(zip(order, ROW)):
    st = [0, 1, 2, 3, 4, 4, 3, 2, 1, 0][i]
    dx_u = 0.5 * max(0.0, L_LO_TARGET - lo_base[i])
    x_u = XH - 12.0 - dx_u
    g = Guide(f"L{i+1}", *ro[i], 180); d = y + ref + 2 * R - g.y
    g.X(XR - 135 - 12 * st - max(0.0, R - 20.0) * 2.0).J(-d).X(x_u).B(90).B(90).X(XH).end()
    xp_vp, xp_vn = receiver(i, XH, y, X_PAD_R)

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
lock = None
if SPEC.get("lock"):
    lock = laser_lock(round(g_ref.pts[0][0] + 60.0 + R + 190.0, 1), min(p[1] for p in g_ref.pts), YB)
    q, e = oven(); lock["ovens"] = [[0.0, 0.0, q, e, "CH", "CHG"]]
    for sg, n, ye in ((1, "CH", YTOP), (-1, "CHG", YB)): m2(-16.0, sg * q, 16.0, ye); pad(n, 0.0, ye)

xl = mark_crossings()

DIE = (XE, YB - 50, X_PAD_R + 55.0, YTOP + 50); rect("DIE", *DIE)
nets = [["laser", "tap_in.i1"], ["tap_in.o1", "tap_out.i1"], ["tap_in.o2", "tap_out.i2"], ["tap_out.o1", "split6.i1"], ["tap_out.o2", "split10.i1"]] + [[f"split6.o{k+1}", "cavity." + f] for k, f in enumerate(feeds)]
hy = lambda i, k: f"hyb{i+1}.i{k}"; nets += [["cavity." + n, hy(i, 2)] for i, n in enumerate(order)] + [[f"split10.o{i+1}", hy(i, 1)] for i in range(10)] + [[f"hyb{i+1}.o{k+1}", f"pd{i+1}.{k+1}"] for i in range(10) for k in range(4)]
if lock:
    nets = [n for n in nets if n != ["tap_out.o2", "split10.i1"]] + [["tap_out.o2", "lock_tap.i1"], ["lock_tap.o1", "split10.i1"], ["lock_tap.o2", "lock_ring.i1"], ["lock_ring.through", "lockpd.through"], ["lock_ring.drop", "lockpd.drop"]]
write(PRE)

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
