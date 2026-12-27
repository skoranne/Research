#!/usr/bin/env python3
"""Checks of the layout, from the GDS alone:   python3 check_layout.py out/billiard [--plant]
1. optics: the film outside the parts falls into pieces; a piece is a net, its ends are the pins that lie on it, crossings join opposite pieces. Compared with the netlist.
2. wiring: metal 1, cuts and metal 2 fall into nets; every photodiode contact, heater end and pad must be on the right one.
3. every heater lies on the middle of its guide.
4. rules: KLayout with rules.drc (assumed rules), if KLayout is installed.
--plant repeats the checks on copies with planted faults, which must all be found."""
import json, os, subprocess, sys, tempfile
import gdstk
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); KL = os.environ.get("KLAYOUT", "/Applications/KLayout/klayout.app/Contents/MacOS/klayout")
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
    ok = 0
    for n, (x, y) in J["pins"].items():                                                       # cathode above, anode below every photodiode
        if not n.startswith("pd"): continue
        i, k = n[2:].split("."); w = J["pd_width"] / 2 + 1; want = {"1": ("VP", "I" + i), "2": ("VP", "Q" + i), "3": ("Q" + i, "VN"), "4": ("I" + i, "VN")}[k]; got = (m1(x + 150, y + w), m1(x + 150, y - w))
        for g, t in zip(got, want): ok += g == pad[t]; g == pad[t] or err.append(f"{n} not on {t}")
    for h, (x0, x1, y, p, q) in J["heaters"].items():
        for x, t in ((x0, p), (x1, q)): ok += m1(x, y) == pad[t]; m1(x, y) == pad[t] or err.append(f"heater {h} not on {t}")
    return err, ok
def heaters(P, J):
    err = []; g = pieces(P[1, 0]); bb = [p.bounding_box() for p in g]; a, b = J["guide_width"] / 2 - 0.025, J["guide_width"] / 2 + 0.035      # just inside and just outside the edges
    for h, (x0, x1, y, _, _) in J["heaters"].items():
        for x in np.linspace(x0 + 5, x1 - 5, 61):
            if not (where(g, bb, x, y + a) and where(g, bb, x, y - a) and not where(g, bb, x, y + b) and not where(g, bb, x, y - b)): err.append(f"heater {h} off its guide at {x:.0f}"); break
    return err
def rules(f):
    if not os.path.exists(KL): return None
    o = tempfile.mktemp(suffix=".lyrdb"); subprocess.run([KL, "-b", "-r", os.path.join(HERE, "rules.drc"), "-rd", "input=" + os.path.abspath(f), "-rd", "output=" + o], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); t = open(o).read(); os.remove(o)
    c = {}
    for i in t.split("<item>")[1:]: k = i.split("<category>")[1].split("</category>")[0].strip("'"); c[k] = c.get(k, 0) + 1
    return c
def report(f, J, name, drc=True):
    P = load(f); e1, n1 = optics(P, J); e2, n2 = wiring(P, J); e3 = heaters(P, J); r = rules(f) if drc else {}
    print(f"{name}: optical nets {n1} of {len(J['nets'])}, contacts {n2} of {80 + 2 * len(J['heaters'])}, faults {len(e1) + len(e2) + len(e3)}, rule violations {'KLayout not found' if r is None else sum(r.values())} {r or ''}")
    for e in (e1 + e2 + e3)[:4]: print("   ", e)
    return len(e1) + len(e2) + len(e3) + sum((r or {}).values())
def plant(P, how):
    Q = {k: list(v) for k, v in P.items()}; cut = lambda k, x0, y0, x1, y1: Q.__setitem__(k, gdstk.boolean(Q[k], gdstk.rectangle((x0, y0), (x1, y1)), "not", precision=1e-3, layer=k[0], datatype=k[1])); add = lambda k, x0, y0, x1, y1: Q[k].append(gdstk.rectangle((x0, y0), (x1, y1), layer=k[0], datatype=k[1]))
    if how == "gap in a guide": cut((1, 0), -300, 120, -299.7, 130)
    if how == "two guides joined": add((1, 0), -300, 25, -299.5, 75)
    if how == "crossing left out": Q[1, 30].pop(0)
    if how == "metal open": cut((11, 0), 800, 0, 806, 700)
    if how == "metal short": add((11, 0), 900, 500, 904, 600)
    if how == "missing cut": Q[12, 0].pop(10)
    if how == "heater shifted": Q[1, 0] = [p.copy() for p in Q[1, 0]]; cut((1, 0), -400, 74, -390, 76); add((1, 0), -400.1, 75.4 - J["guide_width"] / 2, -389.9, 75.4 + J["guide_width"] / 2)
    if how == "guides too close": add((1, 0), -300, 125.6, -260, 126.05)
    return Q
if __name__ == "__main__":
    f = sys.argv[1]; J = json.load(open(f + ".json")); bad = report(f + ".gds", J, "layout")
    if "--plant" in sys.argv:
        P = load(f + ".gds"); T = tempfile.mkdtemp(); missed = 0
        for k, h in enumerate(("gap in a guide", "two guides joined", "crossing left out", "metal open", "metal short", "missing cut", "heater shifted", "guides too close")):
            c = gdstk.Cell("X"); [c.add(p) for v in plant(P, h).values() for p in v]; l = gdstk.Library(); l.add(c); g = os.path.join(T, f"{k}.gds"); l.write_gds(g, max_points=8000); missed += report(g, J, "planted, " + h, drc=h == "guides too close") == 0; os.remove(g)
        os.rmdir(T); print(f"planted faults missed: {missed}"); bad += missed
    sys.exit(bad != 0)
