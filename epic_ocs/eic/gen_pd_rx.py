#!/usr/bin/env python3
"""Transistor-level layout of the photodiode receiver of the EPIC tiles, SKY130.   python3 gen_pd_rx.py [OUTDIR]

Circuit: a 1:1 current mirror (M1, M2) takes the reference current out of pdin; light brings more than that and lifts pdin, dark
lets it fall; two inverters make the 1.8 V level rx (light = 1). M1, M2, N1, P1 are 5 V transistors because a strong
light lifts pdin above VDD. Same slot frame as gen_hv_stage.py (whose transistor generator is used): u -35..35, v 0..150, power rings on
met5 at v 10-30 (VSS) and 40-60 (VDD); rx on the inner patch (0, 2), pdin on the met5 strip v 146-150 at u = 0, iref on a met5 strip
at u = 30 .. 34 (the die takes it to the next pad).
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "out")
src = open(os.path.join(HERE, "gen_hv_stage.py")).read()
exec(src[src.index("import gdstk"):src.index("# ---------------------------------------------------------------- the circuit")])      # LAY, R, mos, cuts, stack
exec(src[src.index("def via4s"):src.index("RING = {")])                                                                                # via4s, trunk
NROW = [("N2", "n", 0, 2, 0.15, 2, "n1", "rx", "vss"), ("M1", "n", 1, 5, 1.0, 2, "iref", "iref", "vss"), ("M2", "n", 1, 5, 1.0, 2, "iref", "pdin", "vss"), ("N1", "n", 1, 5, 0.5, 2, "pdin", "n1", "vss")]
PROW = [("P2", "p", 0, 4, 0.15, 2, "n1", "rx", "vdd"), ("P1", "p", 1, 10, 0.5, 2, "pdin", "n1", "vdd")]
TRACKS = ["rx", "n1", "iref", "pdin"]; X_LV, X_HV, GAP = -16.0, -9.0, 2.2; V_N = 8.0
VT0 = V_N + 5.8 + 1.5; TP = 1.2; V_P = VT0 + TP * (len(TRACKS) - 1) + 1.5 + 12.8; VT = {n: g(VT0 + TP * i) for i, n in enumerate(TRACKS)}
def place(row, v0, flip, xhv):
    x, devs = X_LV, {}
    for (nm, kind, hv, W, Lg, nf, G, D, S) in row:
        if hv and x < xhv: x = xhv
        d = mos(kind, hv, W, Lg, nf, x, v0, flip); d.update(net={"G": G, "D": D, "S": S}, kind=kind, hv=hv, W=W, L=Lg, nf=nf); devs[nm] = d; x = d["x1"] + GAP
    return devs
def risers(devs): return [r for d in devs.values() for r in ((d["net"]["G"], g(d["x0"] + 0.3), d["G"]), (d["net"]["D"], g(d["x1"] - 0.3), d["D"]))]
def clash(rs):                                                   # two risers of different nets that pass each other closer than 0.6 um
    sp = lambda r: (min(r[2], VT[r[0]]) - 0.25, max(r[2], VT[r[0]]) + 0.25)
    return any(a[0] != b[0] and abs(a[1] - b[1]) < 0.6 and sp(a)[0] < sp(b)[1] + 0.3 and sp(b)[0] < sp(a)[1] + 0.3 for i, a in enumerate(rs) for b in rs[i + 1:])
shift = 0.0
while True:                                                      # shift the p row until no risers clash
    mark = len(rects); X_LV = -16.0; N = place(NROW, V_N, False, X_HV); X_LV = g(-16.0 + shift); P = place(PROW, V_P, True, X_HV + 1.0 + shift)
    if not clash(risers(N) + risers(P)): break
    del rects[mark:]; shift = g(shift + 0.1); assert shift < 4
ext = {}
for d in list(N.values()) + list(P.values()):                    # source and body on one rail; risers of gate and drain to the met3 tracks
    R("met1", d["x0"] - 1.0, d["S"] - 0.2, d["x0"], d["S"] + 0.2); R("met1", d["x0"] - 1.0, d["B"] - 0.15, d["x0"], d["B"] + 0.15); R("met1", d["x0"] - 1.0, d["B"], d["x0"] - 0.6, d["S"])
    for net, x, v, lay in ((d["net"]["G"], g(d["x0"] + 0.3), d["G"], "met1"), (d["net"]["D"], g(d["x1"] - 0.3), d["D"], "met2")):
        t = VT[net]; R("met2", x - 0.15, min(v, t) - 0.25, x + 0.15, max(v, t) + 0.25); R("via2", x - 0.1, t - 0.1, x + 0.1, t + 0.1)
        if lay == "met1": R("via", x - 0.075, v - 0.075, x + 0.075, v + 0.075)
        a, b = ext.get(net, (x, x)); ext[net] = (min(a, x), max(b, x))
ext["rx"] = (-19.5, ext["rx"][1]); ext["pdin"] = (min(ext["pdin"][0], 0.0), max(ext["pdin"][1], 14.0)); ext["iref"] = (ext["iref"][0], 18.0)
for net, (a, b) in ext.items(): R("met3", a - 0.4, VT[net] - 0.2, b + 0.4, VT[net] + 0.2)
nwl = P["P2"]; nwh = P["P1"]
R("nwell", nwl["x0"] - 0.4, nwl["dlo"] - 0.4, nwl["x1"] + 0.4, V_P + 0.4); R("nwell", nwh["x0"] - 0.5, nwh["dlo"] - 0.5, nwh["x1"] + 0.5, V_P + 0.5)
hvn = [d for d in N.values() if d["hv"]]; R("hvi", min(hvn[0]["x0"], nwh["x0"]) - 1.5, V_N - 3.0, max(hvn[-1]["x1"], nwh["x1"]) + 1.5, V_P + 1.5)
bn, bp = N["N2"]["B"], P["P2"]["B"]
R("met1", -28.0, bn - 0.15, hvn[-1]["x1"], bn + 0.15); stack(-27.5, bn, "met1", "met4"); trunk("vss", -27.5, bn, (10, 30))
R("met1", -23.0, bp - 0.15, nwh["x1"], bp + 0.15); stack(-22.5, bp, "met1", "met4"); trunk("vdd", -22.5, bp, (40, 60))
def to_pad(net, x):                                              # met4 from the track to the met5 strip at the pads
    stack(x, VT[net], "met3", "met4"); R("met4", x - 1.5, VT[net] - 0.5, x + 1.5, 149.6); labels.append((net, "met4", x, 140.0))
    for dv in (146.6, 148.2):
        for dx in (-0.8, 0.8): R("via4", x + dx - 0.4, dv, x + dx + 0.4, dv + 0.8)
    R("met5", x - 4.0, 146.0, x + 4.0, 150.0)
to_pad("pdin", 14.0 - 14.0)
stack(18.0, VT["iref"], "met3", "met4"); R("met4", 16.5, VT["iref"] - 0.5, 19.5, 137.0); labels.append(("iref", "met4", 18.0, 132.0))
for dv in (133.2, 134.8): R("via4", 17.6, dv, 18.4, dv + 0.8)
R("met5", 14.0, 132.0, 35.0, 137.0)
R("met2", -1.0, 1.0, 1.0, 3.0); R("met3", -1.0, 1.0, 1.0, 3.0); cuts("via2", 0.2, 0.45, 0.0, 2.0, 2, 2)
R("met3", -19.9, 1.8, 0.0, 2.2); R("met3", -19.9, 1.8, -19.5, VT["rx"] + 0.2); labels.append(("rx", "met3", 0.0, 2.0))
lib = gdstk.Library(unit=1e-6, precision=1e-9); cell = lib.new_cell("pd_rx")
for (l, a, b, c, d) in rects: cell.add(gdstk.rectangle((a, b), (c, d), layer=LAY[l][0], datatype=LAY[l][1]))
for (t, l, x, y) in labels: cell.add(gdstk.Label(t, (x, y), layer=LAY[l][0], texttype=5))
lib.write_gds(os.path.join(OUT, "pd_rx.gds"))
MODEL = {("n", 0): "sky130_fd_pr__nfet_01v8", ("p", 0): "sky130_fd_pr__pfet_01v8", ("n", 1): "sky130_fd_pr__nfet_g5v0d10v5", ("p", 1): "sky130_fd_pr__pfet_g5v0d10v5"}
with open(os.path.join(HERE, "pd_rx_lvs.spice"), "w") as f:
    f.write("* photodiode receiver (written by gen_pd_rx.py), total width per transistor\n.subckt pd_rx pdin iref rx vdd vss\n")
    for nm, d in list(N.items()) + list(P.items()): f.write(f"M{nm} {d['net']['D']} {d['net']['G']} {d['net']['S']} {'vss' if d['kind'] == 'n' else 'vdd'} {MODEL[(d['kind'], d['hv'])]} W={d['W'] * d['nf']}u L={d['L']}u\n")
    f.write(".ends\n")
print("pd_rx:", len(rects), "rectangles, tracks", VT, "V_P", V_P)
