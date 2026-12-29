#!/usr/bin/env python3
"""Checks of the layout, from the GDS alone:   python3 check_layout.py out/billiard [--plant]
1. optics: the film outside the parts falls into pieces; a piece is a net, its ends are the pins that lie on it, crossings join opposite pieces. Compared with the netlist.
2. wiring: metal 1, cuts and metal 2 fall into nets; every photodiode contact, heater end and pad must be on the right one.
3. every heater lies on the middle of its guide and is flanked by thermal-isolation trenches.
4. path-length matching & passive-off tap bias check.
5. rules: KLayout with rules.drc (assumed rules), if KLayout is installed.
--plant repeats the checks on copies with planted faults, which must all be found."""
import concurrent.futures, contextlib, io, json, os, subprocess, sys, tempfile
import gdstk
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KL = os.environ.get("KLAYOUT", "/Applications/KLayout/klayout.app/Contents/MacOS/klayout")

class UF(dict):
    def find(s, a):
        s.setdefault(a, a)
        while s[a] != a: s[a] = s[s[a]]; a = s[a]
        return a
    def join(s, a, b): s[s.find(a)] = s.find(b)

def load(f):
    P = {}
    for p in gdstk.read_gds(f).top_level()[0].get_polygons(): P.setdefault((p.layer, p.datatype), []).append(p)
    return P

def pieces(ps): return gdstk.boolean(ps, [], "or", precision=1e-3)
def where(ps, bb, x, y): return [i for i, p in enumerate(ps) if bb[i][0][0] - 1e-6 <= x <= bb[i][1][0] + 1e-6 and bb[i][0][1] - 1e-6 <= y <= bb[i][1][1] + 1e-6 and gdstk.any_inside([(x, y)], p)]

def optics(P, J):
    core = gdstk.boolean(P[1, 0], P[1, 20] + P.get((1, 30), []) + P[30, 0], "not", precision=1e-3); bb = [p.bounding_box() for p in core]; U = UF(); err = []; on = {}
    for x in P.get((1, 30), []):
        (x0, y0), (x1, y1) = x.bounding_box(); cx, cy = (x0 + x1) / 2, (y0 + y1) / 2; e = 0.05; q = [where(core, bb, *v) for v in ((x0 - e, cy), (x1 + e, cy), (cx, y0 - e), (cx, y1 + e))]
        if any(len(v) != 1 for v in q): err.append(f"crossing at {cx:.1f}, {cy:.1f} with an open arm"); continue
        U.join(q[0][0], q[1][0]); U.join(q[2][0], q[3][0])
    for n, (x, y) in J["pins"].items():
        if n.startswith("pad."): continue
        w = where(core, bb, x, y); (on.setdefault(U.find(w[0]), []).append(n) if len(w) == 1 else err.append(f"pin {n} on {len(w)} guides"))
    got, want = {frozenset(v) for v in on.values()}, {frozenset(v) for v in J["nets"]}
    return err + ["not in the netlist: " + " - ".join(sorted(v)) for v in got - want] + ["missing: " + " - ".join(sorted(v)) for v in want - got], len(got & want)

def wiring(P, J):
    a, b = pieces(P[11, 0]), pieces(P[13, 0]); ba, bb = [p.bounding_box() for p in a], [p.bounding_box() for p in b]; U = UF(); err = []
    for v in P[12, 0]:
        c = v.points.mean(0); i, j = where(a, ba, *c), where(b, bb, *c); U.join(("1", i[0]), ("2", j[0])) if i and j else err.append(f"cut without metal at {c}")
    m1 = lambda x, y: (lambda w: U.find(("1", w[0])) if w else None)(where(a, ba, x, y)); pad = {n[4:]: m1(x, y) for n, (x, y) in J["pins"].items() if n.startswith("pad.")}
    if len(set(pad.values())) != len(pad) or None in pad.values(): err.append("pads shorted or open: " + " ".join(k for k, v in pad.items() if list(pad.values()).count(v) > 1))
    ok = 0; pd_len = J.get("pd_length", 200.0); x_probe = min(150.0, 0.7 * pd_len)
    for n, (x, y) in J["pins"].items():
        if not n.startswith("pd"): continue
        i, k = n[2:].split("."); w = J["pd_width"] / 2 + 1; want = {"1": ("VP", "I" + i), "2": ("VP", "Q" + i), "3": ("Q" + i, "VN"), "4": ("I" + i, "VN")}[k]; got = (m1(x + x_probe, y + w), m1(x + x_probe, y - w))
        for g, t in zip(got, want): ok += g == pad[t]; g == pad[t] or err.append(f"{n} not on {t}")
    for h, (x0, x1, y, p, q) in J["heaters"].items():
        for x, t in ((x0, p), (x1, q)): ok += m1(x, y) == pad[t]; m1(x, y) == pad[t] or err.append(f"heater {h} not on {t}")
    if J.get("lock"):
        K = J["lock"]; w = J["pd_width"] / 2 + 1; want = [(x, y, t) for (x, y), t in zip(K["heater"], ("LH", "LHG"))] + [(x + x_probe, y + s * w, t) for (x, y), a in ((K["pds"]["drop"], "LD"), (K["pds"]["through"], "LT")) for s, t in ((1, "LB"), (-1, a))] + [(x, y + s * c, t) for x, y, _, c, p, g in K["ovens"] for s, t in ((1, p), (-1, g))]
        for x, y, t in want: g = m1(x, y); ok += g == pad[t]; g == pad[t] or err.append(f"lock contact at {x:.0f}, {y:.0f} not on {t}")
    return err, ok

def heaters(P, J):
    err = []; g = pieces(P[1, 0]); bb = [p.bounding_box() for p in g]; a, b = J["guide_width"] / 2 - 0.025, J["guide_width"] / 2 + 0.035
    tr = P.get((15, 0), []); btr = [p.bounding_box() for p in tr]
    for h, (x0, x1, y, _, _) in J["heaters"].items():
        for x in np.linspace(x0 + 5, x1 - 5, 61):
            if not (where(g, bb, x, y + a) and where(g, bb, x, y - a) and not where(g, bb, x, y + b) and not where(g, bb, x, y - b)): err.append(f"heater {h} off its guide at {x:.0f}"); break
        if tr:
            xm = 0.5 * (x0 + x1)
            if not (where(tr, btr, xm, y + 4.0) and where(tr, btr, xm, y - 4.0)):
                err.append(f"heater {h} missing thermal-isolation trenches")
    return err

def ring(P, J):
    """The ring of the lock: closed, on its circle, the right gaps to both buses, under its heater."""
    if not J.get("lock"): return []
    err = []; g = pieces(P[1, 0]); bb = [p.bounding_box() for p in g]; hb = P[10, 0]; hbb = [p.bounding_box() for p in hb]; x, y, r = J["lock"]["ring"]; w = J["guide_width"] / 2
    for t in np.linspace(0, 2 * np.pi, 73):
        u = lambda q: (x + q * np.cos(t), y + q * np.sin(t))
        if not (where(g, bb, *u(r - w + 0.03)) and where(g, bb, *u(r + w - 0.03))) or where(g, bb, *u(r - w - 0.04)) or where(g, bb, *u(r + w + 0.04)): err.append(f"lock ring broken or displaced at {np.degrees(t):.0f} deg"); break
        if abs(np.degrees(t) - 90) > 32 and not where(hb, hbb, *u(r)): err.append(f"lock ring without heater at {np.degrees(t):.0f} deg"); break
    for n, (ox, oy, q, *_) in enumerate(J["lock"]["ovens"]):
        if not all(where(hb, hbb, ox + a * (q - 0.5), oy + b * (q - 0.5)) for a in (-1, 0, 1) for b in (-1, 0, 1)) or q < 35: err.append(f"oven {n + 1} does not cover the cavity")
    for s in (-1, 1):
        e = x + s * (r + w + J["lock"]["gap"])
        if where(g, bb, e - s * 0.03, y) or not where(g, bb, e + s * 0.03, y): err.append("gap between ring and guide wrong")
    return err

def matching(J):
    err = []; m = J.get("matching")
    if not m: return [] if J.get("tap_offset_um", 0) > 0.05 else ["tap not dark without power"]
    if m["feed_spread_um"] > 2.0: err.append(f"feed path spread {m['feed_spread_um']} um > 2 um")
    if m["read_spread_um"] > 2.0: err.append(f"readout path spread {m['read_spread_um']} um > 2 um")
    if m["lo_spread_um"] > 2.0: err.append(f"LO path spread {m['lo_spread_um']} um > 2 um")
    if m["sig_lo_mismatch_um"] > 5.0: err.append(f"signal-LO mismatch {m['sig_lo_mismatch_um']} um > 5 um")
    if m["tap_offset_um"] < 0.05: err.append(f"passive-off tap offset {m['tap_offset_um']} um missing")
    return err

def rules(f):
    if not os.path.exists(KL): return None
    o = tempfile.mktemp(suffix=".lyrdb"); subprocess.run([KL, "-b", "-r", os.path.join(HERE, "rules.drc"), "-rd", "input=" + os.path.abspath(f), "-rd", "output=" + o], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); t = open(o).read(); os.remove(o)
    c = {}
    for i in t.split("<item>")[1:]: k = i.split("<category>")[1].split("</category>")[0].strip("'"); c[k] = c.get(k, 0) + 1
    return c

def report(f, J, name, drc=True):
    P = load(f); e1, n1 = optics(P, J); e2, n2 = wiring(P, J); e3 = heaters(P, J); e4 = matching(J) + ring(P, J); r = rules(f) if drc else {}
    print(f"{name}: optical nets {n1} of {len(J['nets'])}, contacts {n2} of {80 + 2 * len(J['heaters']) + (6 + 2 * len(J['lock']['ovens']) if J.get('lock') else 0)}, faults {len(e1) + len(e2) + len(e3) + len(e4)}, rule violations {'KLayout not found' if r is None else sum(r.values())} {r or ''}")
    for e in (e1 + e2 + e3 + e4)[:4]: print("   ", e)
    return len(e1) + len(e2) + len(e3) + len(e4) + sum((r or {}).values())

def plant(P, J, how):
    Q = {k: list(v) for k, v in P.items()}
    cut = lambda k, x0, y0, x1, y1: Q.__setitem__(k, gdstk.boolean(Q[k], gdstk.rectangle((x0, y0), (x1, y1)), "not", precision=1e-3, layer=k[0], datatype=k[1]))
    add = lambda k, x0, y0, x1, y1: Q[k].append(gdstk.rectangle((x0, y0), (x1, y1), layer=k[0], datatype=k[1]))
    h_f2, h_f3, h_f4 = [J["heaters"][k] for k in J["heaters"]][:3]
    xm = 0.5 * (h_f2[0] + h_f2[1]); pd1 = J["pins"]["pd1.1"]; pd2 = J["pins"]["pd2.1"]; pd_l = J.get("pd_length", 200.0)
    if how == "gap in a guide": cut((1, 0), xm, h_f2[2] - 5, xm + 0.3, h_f2[2] + 5)
    if how == "two guides joined": add((1, 0), xm, min(h_f3[2], h_f4[2]), xm + 0.5, max(h_f3[2], h_f4[2]))
    if how == "crossing left out": Q[1, 30].pop(0)
    if how == "metal open": cut((11, 0), pd1[0] + pd_l + 5, pd2[1] - 50, pd1[0] + pd_l + 12, pd1[1] + 50)
    if how == "metal short": add((11, 0), pd1[0] + pd_l + 60, pd2[1], pd1[0] + pd_l + 64, pd1[1])
    if how == "missing cut": Q[12, 0] = [p for p in Q[12, 0] if abs(p.points[:, 0].mean() - h_f2[1]) > 8 or abs(p.points[:, 1].mean() - h_f2[2]) > 8]
    if how == "heater shifted":
        Q[1, 0] = [p.copy() for p in Q[1, 0]]; cut((1, 0), xm - 10, h_f3[2] - 1, xm, h_f3[2] + 1)
        add((1, 0), xm - 10.1, h_f3[2] + 0.4 - J["guide_width"] / 2, xm + 0.1, h_f3[2] + 0.4 + J["guide_width"] / 2)
    if how == "guides too close": add((1, 0), xm, h_f2[2] + J["guide_width"] / 2 + 0.4, xm + 40, h_f2[2] + J["guide_width"] / 2 + 0.85)
    if how == "trench too close": add((15, 0), xm, h_f2[2] + 1.0, xm + 30, h_f2[2] + 3.5)
    if how == "ring gap filled": r = J["lock"]["ring"]; w = J["guide_width"] / 2; add((1, 0), r[0] - r[2] - w - J["lock"]["gap"] - 0.01, r[1] - 1, r[0] - r[2] - w + 0.01, r[1] + 1)
    if how == "oven too small": Q[10, 0] = gdstk.boolean(Q[10, 0], gdstk.rectangle((J["lock"]["ovens"][-1][0] + 20, J["lock"]["ovens"][-1][1] - 60), (J["lock"]["ovens"][-1][0] + 60, J["lock"]["ovens"][-1][1] + 60)), "not", precision=1e-3, layer=10, datatype=0)
    if how == "ring cut": r = J["lock"]["ring"]; cut((1, 0), r[0] - 0.2, r[1] - r[2] - 1, r[0] + 0.2, r[1] - r[2] + 1)
    if how == "lock diode open": q = J["lock"]["pds"]["drop"]; cut((11, 0), q[0] + 84, q[1] - 6.5, q[0] + 88, q[1] - 2.0); cut((11, 0), q[0] + 40, q[1] - 6.5, q[0] + 44, q[1] - 2.0)
    return Q

def planted(f, h):
    """Checks a copy with one planted fault; returns the number of faults found and the report."""
    P = load(f + ".gds"); J = json.load(open(f + ".json")); c = gdstk.Cell("X"); [c.add(p) for v in plant(P, J, h).values() for p in v]; l = gdstk.Library(); l.add(c); g = tempfile.mktemp(suffix=".gds"); l.write_gds(g, max_points=8000); o = io.StringIO()
    with contextlib.redirect_stdout(o): n = report(g, J, "planted, " + h, drc=h in ("guides too close", "trench too close"))
    os.remove(g); return n, o.getvalue()

if __name__ == "__main__":
    f = sys.argv[1]; J = json.load(open(f + ".json")); bad = report(f + ".gds", J, "layout")
    if "--plant" in sys.argv:
        faults = ("gap in a guide", "two guides joined", "crossing left out", "metal open", "metal short", "missing cut", "heater shifted", "guides too close", "trench too close") + (("ring gap filled", "ring cut", "oven too small", "lock diode open") if J.get("lock") else ())
        with concurrent.futures.ProcessPoolExecutor(4) as X: R = list(X.map(planted, [f] * len(faults), faults))
        for n, t in R: print(t, end="")
        missed = sum(n == 0 for n, _ in R); print(f"planted faults missed: {missed}"); bad += missed
    sys.exit(bad != 0)
