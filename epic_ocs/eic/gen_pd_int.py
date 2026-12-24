#!/usr/bin/env python3
"""Transistor-level layout of the photodiode integrator pd_int (netlist pd_int.inc), SKY130.   python3 gen_pd_int.py [OUTDIR]   -> pd_int.gds, pd_int_lvs.spice

Frame like gen_pd_rx.py: u -35..35, v 0..150, power rings on met5 at v 10-30 (VSS) and 40-60 (VDD), x on the met5 strip at v 146-150. Three equal MIM
capacitors (two outputs, one reference) share a grounded bottom plate at v 66-88. Control and output pins on met3 at the right edge, u = 35.
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "out")
src = open(os.path.join(HERE, "gen_hv_stage.py")).read()
exec(src[src.index("import gdstk"):src.index("# ---------------------------------------------------------------- the circuit")]); exec(src[src.index("def via4s"):src.index("RING = {")]); LAY["capm"] = (89, 44)
NROW = [("SN", "n", 2, 0.15, 1, "rst", "xr", "vref"), ("RN", "n", 2, 0.15, 1, "rst", "x", "vref"), ("VN", "n", 2, 0.15, 2, "rst", "rstb", "vss"), ("T2", "n", 4, 0.15, 2, "amp", "t", "vss"), ("T1", "n", 5, 0.5, 4, "vb", "s", "t"), ("I1", "n", 5, 0.5, 4, "x", "on", "s"), ("I2", "n", 5, 0.5, 4, "xr", "op", "s")]
PROW = [("SP", "p", 4, 0.15, 1, "rstb", "xr", "vref"), ("RP", "p", 4, 0.15, 1, "rstb", "x", "vref"), ("VP", "p", 4, 0.15, 2, "rst", "rstb", "vdd"), ("P1", "p", 4, 0.15, 2, "rstb", "on", "vdd"), ("P2", "p", 4, 0.15, 2, "rstb", "op", "vdd")]
TRACKS = ["vref", "rst", "rstb", "amp", "vb", "t", "s", "x", "xr", "on", "op"]; PINS = ["vref", "rst", "amp", "vb", "on", "op"]; GAP = 2.4; V_N = 5.0; TP = 1.2
VT0 = V_N + 5.8 + 1.5; V_P = g(VT0 + TP * (len(TRACKS) - 1) + 1.5 + 6.8); VT = {n: g(VT0 + TP * i) for i, n in enumerate(TRACKS)}
def place(row, x, v0, flip):
    devs = {}
    for (nm, kind, W, Lg, nf, G, D, S) in row:
        d = mos(kind, 0, W, Lg, nf, x, v0, flip); d.update(net={"G": G, "D": D, "S": S}, kind=kind, W=W, L=Lg, nf=nf); devs[nm] = d; x = g(d["x1"] + GAP)
    return devs
def risers(devs):                                                # gate, drain, and the source where it is not on a rail
    out = []
    for d in devs.values():
        out += [(d["net"]["G"], g((d["x0"] + d["x1"]) / 2) if d["nf"] == 1 else g(d["x0"] + 0.3), d["G"], "met1"), (d["net"]["D"], g(d["x1"] + 0.3) if d["nf"] == 1 else g(d["x1"] - 0.3), d["D"], "met2")]
        if d["net"]["S"] not in ("vss", "vdd"): out.append((d["net"]["S"], g(d["x0"] - 0.65), d["S"], "met1"))
    return out
def clash(rs):
    sp = lambda r: (min(r[2], VT[r[0]]) - 0.25, max(r[2], VT[r[0]]) + 0.25)
    return any(a[0] != b[0] and abs(a[1] - b[1]) < 0.45 and sp(a)[0] < sp(b)[1] + 0.3 and sp(b)[0] < sp(a)[1] + 0.3 for i, a in enumerate(rs) for b in rs[i + 1:])
shift = 0.0
while True:
    mark = len(rects); N = place(NROW, -19.0, V_N, False); P = place(PROW, g(-19.0 + shift), V_P, True); rs = risers(N) + risers(P)
    if not clash(rs): break
    del rects[mark:]; shift = g(shift + 0.05); assert shift < 18, "risers clash"
ext = {}
for d in list(N.values()) + list(P.values()):
    if d["net"]["S"] in ("vss", "vdd"): R("met1", d["x0"] - 1.0, d["S"] - 0.2, d["x0"], d["S"] + 0.2); R("met1", d["x0"] - 1.0, d["B"], d["x0"] - 0.6, d["S"])
    else: R("met1", d["x0"] - 0.85, d["S"] - 0.2, d["x0"], d["S"] + 0.2)
    if d["nf"] == 1: R("met2", d["x1"] - 0.6, d["D"] - 0.25, d["x1"] + 0.45, d["D"] + 0.25)
for net, x, v, lay in rs:
    t = VT[net]; R("met2", x - 0.15, min(v, t) - 0.25, x + 0.15, max(v, t) + 0.25); R("via2", x - 0.1, t - 0.1, x + 0.1, t + 0.1)
    if lay == "met1": R("via", x - 0.075, v - 0.075, x + 0.075, v + 0.075)
    a, b = ext.get(net, (x, x)); ext[net] = (min(a, x), max(b, x))
CAPX = {"on": -15.0, "op": 5.0, "xr": 25.0}; XR = 15.0; ext["x"] = (ext["x"][0], max(ext["x"][1], XR))
for n, x in CAPX.items(): ext[n] = (min(ext[n][0], x), max(ext[n][1], x))
for n in PINS: ext[n] = (ext[n][0], 34.6); labels.append((n, "met3", 34.0, VT[n]))
for net, (a, b) in ext.items(): R("met3", a - 0.4, VT[net] - 0.2, b + 0.4, VT[net] + 0.2)
# wells and rails
pl = list(P.values()); R("nwell", pl[0]["x0"] - 0.4, pl[0]["dlo"] - 0.4, pl[-1]["x1"] + 0.4, V_P + 0.4); nl = list(N.values())
bn, bp = nl[0]["B"], pl[0]["B"]; R("met1", -28.0, bn - 0.15, nl[-1]["x1"], bn + 0.15); stack(-27.5, bn, "met1", "met4"); trunk("vss", -27.5, bn, (10, 30))
R("met1", -23.0, bp - 0.15, pl[-1]["x1"], bp + 0.15); stack(-22.5, bp, "met1", "met4"); trunk("vdd", -22.5, bp, (40, 60))
# capacitors: met3 plate on vss, capm and met4 on top
CV = 77.0; R("met3", -30.0, CV - 10.0, 34.6, CV + 10.0); R("met4", -29.0, 30.0, -26.0, CV + 5); cuts("via3", 0.2, 0.45, -27.5, CV, 4, 12)
for n, x in CAPX.items():
    R("capm", x - 9.0, CV - 9.0, x + 9.0, CV + 9.0); R("met4", x - 8.5, CV - 8.5, x + 8.5, CV + 8.5); cuts("via3", 0.2, 2.0, x, CV, 8, 8)
    stack(x, VT[n], "met3", "met4"); R("met4", x - 0.5, VT[n] - 0.5, x + 0.5, CV)
stack(XR, VT["x"], "met3", "met4"); R("met4", XR - 0.4, VT["x"] - 0.5, XR + 0.4, 141.0); R("met4", -1.5, 139.0, XR + 0.4, 141.0); R("met4", -1.5, 139.0, 1.5, 149.6); labels.append(("x", "met4", 0.0, 142.0))
for dv in (146.6, 148.2):
    for dx in (-0.8, 0.8): R("via4", dx - 0.4, dv, dx + 0.4, dv + 0.8)
R("met5", -4.0, 146.0, 4.0, 150.0)
lib = gdstk.Library(unit=1e-6, precision=1e-9); cell = lib.new_cell("pd_int")
for (l, a, b, c, d) in rects: cell.add(gdstk.rectangle((a, b), (c, d), layer=LAY[l][0], datatype=LAY[l][1]))
for (t, l, x, y) in labels: cell.add(gdstk.Label(t, (x, y), layer=LAY[l][0], texttype=5))
lib.write_gds(os.path.join(OUT, "pd_int.gds")); MODEL = {"n": "sky130_fd_pr__nfet_01v8", "p": "sky130_fd_pr__pfet_01v8"}
with open(os.path.join(HERE, "pd_int_lvs.spice"), "w") as f:
    f.write("* photodiode integrator (written by gen_pd_int.py), total width per transistor\n.subckt pd_int x vref rst amp vb op on vdd vss\n")
    for nm, d in list(N.items()) + list(P.items()): f.write(f"M{nm} {d['net']['D']} {d['net']['G']} {d['net']['S']} {'vss' if d['kind'] == 'n' else 'vdd'} {MODEL[d['kind']]} W={d['W'] * d['nf']}u L={d['L']}u\n")
    for i, n in enumerate(CAPX): f.write(f"C{i + 1} vss {n} sky130_fd_pr__model__cap_mim C=6.48e-13 A=324p P=72u\n")
    f.write(".ends\n")
print("pd_int:", len(rects), "rectangles, p row shifted", shift, "um, V_P", V_P)
