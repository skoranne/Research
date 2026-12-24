#!/usr/bin/env python3
"""The EPIC chip: photonic interposer (VIRTUAL kit sp90v) with the protected projective-plane switch, seven optical ports, and the bumps and
wiring of six SKY130 dies flipped onto it.      python3 gen_epic.py [system/ocs_epic.json | tpu/ocs_tpu.json]        (after eic/gen_driver_die.py and the three eic/gen_tile_die.py runs)

Port = laser facet -> modulator (the cell of the switch, driven by a 10 V stage) -> switch input;  switch output -> photodiode -> receiver.
Ports 0 host, 1 and 2 KAPORIN, 3 and 4 GDN_HLS, 5 and 6 spare (their modulator and photodiode go to bond pads).
Dies are face down, so their x is mirrored. Wiring: metal 2 vertical, metal 3 horizontal, on a 12 um grid; supplies are drawn here, all other nets
by the maze router route_metal.jl. Writes out/epic_pic.gds, out/epic_chip.json (assembly, nets, probes) and out/epic_light.json (light netlist).
"""
import json, math, os, re, subprocess, sys
CHIP = True; HERE = os.path.dirname(os.path.abspath(__file__)); SPEC = json.load(open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "system", "ocs_epic.json"))); sys.argv = [sys.argv[0]]
PRE = "epic" if SPEC["name"] == "epic" else SPEC["name"].split("_")[0]; LAM = SPEC["link"]["wavelengths_um"]; NL = len(LAM); assert NL in (1, 4)      # prefix of the output files; four wavelengths: four modulators and four photodiodes per port
assert SPEC["switch"]["q"] == 2 and SPEC["switch"]["difference_set"] == [0, 1, 3] and SPEC["switch"]["protection_multiplier"] == 3, "the generators and the driver core are fixed for this switch"
SRC = open(os.path.join(HERE, "gen_pic.py")).read(); __file__ = os.path.join(HERE, "gen_pic.py")
exec(SRC[SRC.index("import json"):SRC.index("# ---------------------------------------------------------------- write-out")])
nsw = len(cellbox); assert nsw == 238
PORTS = [p["name"] for p in SPEC["ports"]]; DIES = [p["die"] for p in SPEC["ports"]]; assert [p["port"] for p in SPEC["ports"]] == list(range(N))
# ---------------------------------------------------------------- the ports: light
YT = Y0 + HUBS_H + 150.0; YM = YT + (900.0 if len(SPEC["link"]["wavelengths_um"]) == 1 else 2050.0); MODW = 4300.0 if len(SPEC["link"]["wavelengths_um"]) == 1 else 4428.0; X0 = lambda a: (900.0 if MODW == 4300.0 else 700.0) + MODW * a; YR = YM - 910.0; DIE_W = xD1 + 460.0
n_old = len(wires); mods, pds, wdm, swio = [], [], [], []; lpd = TECH["photodiode"]["length_um"]; YL = YM + (230.0 if NL == 1 else 640.0)
def dump(x, y):                                                                                  # dark state: the light leaves through this tip into the cladding
    cell.add(gdstk.Polygon([(x, y - W / 2), (x + 30, y - 0.07), (x + 30, y + 0.07), (x, y + W / 2)], layer=L["WG"][0], datatype=L["WG"][1])); rect(L["TIP"], x, y - 3, x + 30, y + 3)
def pdiode(x, y): wg([(x, y), (x + lpd, y)]); wires.pop(); rect(L["PD"], x, y - 6, x + lpd + 4, y + 6); pds.append((x, y, lpd))
NG = 2.03; WL = 12 + CPL["1x2"][1] + 34 + 50 + 34 + CPL["2x2"][1] + 34 + 28                        # group index of the 1.0 x 0.4 um guide (fdtd/), length of a filter cell
def filt(x, y, s, dl):
    """Wavelength filter: the coupler pair of the switch cell with arms of unequal length (dl = lam^2 / (2 ng dlam)); outputs at +-U. A tuning strip lies on the long arm."""
    internal[0] = True; X = lambda d: x + s * d; a0 = 12 + CPL["1x2"][1]; b1 = a0 + 34 + 50 + 34; c1 = b1 + CPL["2x2"][1]; u = {+1: U + dl / 2, -1: U}
    coupler_box("1x2", X(12), y, s, [0.0], [CPL["1x2"][2], -CPL["1x2"][2]]); coupler_box("2x2", X(b1), y, s, [CPL["2x2"][2], -CPL["2x2"][2]], [CPL["2x2"][2], -CPL["2x2"][2]]); y1, y2 = CPL["1x2"][2], CPL["2x2"][2]
    for t in (+1, -1):
        wg([(X(a0 + 12), y + y1 * t), (X(a0 + 34), y + y1 * t), (X(a0 + 34), y + u[t] * t), (X(a0 + 84), y + u[t] * t), (X(a0 + 84), y + y2 * t), (X(b1 - 12), y + y2 * t)])
        wg([(X(c1 + 12), y + y2 * t), (X(c1 + 34), y + y2 * t), (X(c1 + 34), y + U * t), (X(WL), y + U * t)])
    stats["filters"] = stats.get("filters", 0) + 1; internal[0] = False; wdm.append((x, y, s, dl)); return (X(WL), y + U), (X(WL), y - U)
def wdm_tree(x, y, s):
    """1 x 4 filter tree (s = +1 splits, -1 joins): leaves at x + s (2 WL + 50), y + 175, 85, -85, -175 in the order of the wavelengths."""
    d = (LAM[1] - LAM[0]); lam = sum(LAM) / 4; l1 = lam ** 2 / (2 * NG * d); up, dn = filt(x, y, s, l1); out = []
    for (p, t) in ((up, 1), (dn, -1)):
        wg([p, (p[0] + s * 25, p[1]), (p[0] + s * 25, y + 130.0 * t), (p[0] + s * 50, y + 130.0 * t)]); out += filt(p[0] + s * 50, y + 130.0 * t, s, l1 / 2)
    return out
for a in range(N):
    ry, ro = sel_root[a]; xa = X0(a); yl = YL + 127.0 * a; xs = xa + (60 if NL == 1 else 40); wg([(facet(0.0, yl, +1), yl), (xa, yl), (xa, YM), (xs, YM)]); mods.append([])
    if NL == 1: mods[a].append(len(cellbox)); up, dn = mzi(xs, YM, +1); dump(*dn); xe, ye = up
    else:
        lv = wdm_tree(xs, YM, +1); xm0 = lv[0][0] + 50; xj = xm0 + LM + 80 + 2 * WL + 50; js = wdm_tree(xj, YM, -1); xe, ye = xj, YM
        for k, dy in enumerate((405.0, 135.0, -130.0, -405.0)):
            wg([lv[k], (lv[k][0] + 25, lv[k][1]), (lv[k][0] + 25, YM + dy), (xm0, YM + dy)]); mods[a].append(len(cellbox)); up, dn = mzi(xm0, YM + dy, +1); dump(*dn); assert abs(js[k][0] - up[0] - 80) < 1e-6
            yb = up[1]; wg([up, (up[0] + 55, yb), (up[0] + 55, js[k][1]), js[k]] if abs(yb - js[k][1]) > 1 else [up, js[k]])
    xt, yt, xl = xe + (60 if NL == 1 else 30), YT + 350.0 + 50.0 * (N - 1 - a), 100.0 + 40.0 * a
    wg([(xe, ye), (xt, ye), (xt, yt), (xl, yt), (xl, ry), (xA, ry)])
    xr, yo, xp = xD1 + 60.0 + 40.0 * (N - 1 - a), YT + 50.0 * (N - 1 - a), xe + 280.0 if NL == 1 else xa + 1500.0
    yr = YM if NL == 1 else YR; swio.append(((xe, ye), (xp + 60, yr)))
    wg([(xD1, ro), (xr, ro), (xr, yo), (xp, yo), (xp, yr), (xp + 60, yr)]); pds.append([]); pp = pds; pds = []
    if NL == 1: pdiode(xp + 60, YM)
    else:
        for (x, y), dy in zip(wdm_tree(xp + 60, yr, +1), (245.0, 85.0, -85.0, -245.0)):
            if abs(yr + dy - y) > 1: wg([(x, y), (x + 25, y), (x + 25, yr + dy), (x + 50, yr + dy)])
            else: wg([(x, y), (x + 50, y)])
            pdiode(x + 50, yr + dy)
    pp[a] = pds; pds = pp
new = wires[n_old:]; port_cross = {}
def legs(p): return [(p[i], p[i + 1]) for i in range(len(p) - 1)]
allw = wires
for i, p in enumerate(allw):                                                                     # crossings of the port waveguides with each other and with the switch
    for j, q in enumerate(allw):
        if (i < n_old and j < n_old) or i == j: continue
        for (a0, a1) in legs(p):
            if a0[1] != a1[1]: continue
            for (b0, b1) in legs(q):
                if b0[0] != b1[0]: continue
                xh = sorted((a0[0], a1[0])); yv = sorted((b0[1], b1[1])); x, y = b0[0], a0[1]
                if xh[0] < x < xh[1] and yv[0] < y < yv[1]:
                    assert min(x - xh[0], xh[1] - x, y - yv[0], yv[1] - y) >= R + 2, (p, q)
                    crossing(x, y)
                    for k in (i, j): port_cross[k] = port_cross.get(k, 0) + 1
# ---------------------------------------------------------------- the light netlist, from the drawn corner points
key = lambda p: (round(p[0], 2), round(p[1], 2)); node = {}
def nid(p): return node.setdefault(key(p), len(node))
par = {}
def find(a):
    par.setdefault(a, a)
    while par[a] != a: par[a] = par[par[a]]; a = par[a]
    return a
for p in wires: par[find(nid(p[0]))] = find(nid(p[-1]))
light = {"cells": [{"bit": i, "root": find(nid((x, y))), "up": find(nid((x + s * LM, y + U))), "dn": find(nid((x + s * LM, y - U))), "split": s == 1} for i, (x, y, s) in enumerate(cellbox)],
         "laser": [find(nid((150.0, YL + 127.0 * a))) for a in range(N)], "pd": [[find(nid(p[:2])) for p in pds[a]] for a in range(N)], "switch_in": [find(nid(q[0])) for q in swio], "switch_out": [find(nid(q[1])) for q in swio], "filters": [{"x": f[0], "y": f[1], "s": f[2], "dl_um": f[3]} for f in wdm], "wavelengths_um": LAM, "modulator_cell": mods, "ports": PORTS}
wlen = lambda p: sum(abs(b[0] - a[0]) + abs(b[1] - a[1]) for a, b in legs(p))
light["wires"] = [{"a": find(nid(p[0])), "len_um": wlen(p), "crossings": port_cross.get(i, 0)} for i, p in enumerate(wires)]
swc = {}                                                                                         # crossings of the switch's own three channels, by end point
for lst, x, tab in ((ch1, xA1, x1), (ch3, xC, x3)):
    for (yl, yr, net) in lst: swc[find(nid((x, yl)))] = tab.get(net, 0)
for p, D in enumerate(PLANES):
    for h in range(N):
        for r in range(3):
            for c in range(3): swc[find(nid((xB1, Y0 + hub_y0(p, h, r) + 2 * U * c)))] = hub_cross.get(("mesh", p, h, r, c), 0)
nodes = {}                                                                                       # per joined waveguide: length and crossings
for w in light.pop("wires"): e = nodes.setdefault(w["a"], {"len_um": 0.0, "crossings": swc.get(w["a"], 0)}); e["len_um"] += w["len_um"]; e["crossings"] += w["crossings"]
light["nodes"] = nodes
json.dump(light, open(os.path.join(OUT, PRE + "_light.json"), "w"))
# ---------------------------------------------------------------- dies and their bumps
G0 = 12.0; sn = lambda v: round(v / G0) * G0; dies = []
drv = json.load(open(os.path.join(OUT, "driver_die.json"))); XD, YD = sn(DIE_W / 2), sn(Y0 + HUBS_H / 2)
dies.append({"name": "driver", "gds": "driver_die.gds", "top": "ocs_driver_die", "at": [XD, YD], "half": 2950.0, "pads": [(p["signal"], p["x_um"], p["y_um"]) for p in drv["pad_map"]]})
for a, d in enumerate(DIES):
    if d is None: continue
    j = json.load(open(os.path.join(OUT, f"die_{d}.json"))); dies.append({"name": PORTS[a], "gds": f"die_{d}.gds", "top": j["die"], "at": [sn(X0(a) + 60 + (1500 if NL == 1 else 3300)), sn(YM + (300 if NL == 1 else 700) + j["half_um"])], "half": j["half_um"], "pads": [(p["net"], p["x_um"], p["y_um"]) for p in j["pads"]], "port": a})
ytop = max(d["at"][1] + d["half"] for d in dies); BUS = {n: sn(ytop + 150 + 108 * k) for k, n in enumerate(["VHV", "VMID", "VDD", "VSS"])}
YB = sn(BUS["VSS"] + 350); DIE_H = YB + 150.0
metal, terms, probes = {"M2": [], "M3": [], "VIA1": [], "VIA2": []}, {}, []                        # rectangles (x0, y0, x1, y1, net)
def m(ly, x0, y0, x1, y1, net): metal[ly].append((min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1), net))
def vias(ly, x0, y0, x1, y1, net):                                                               # all cuts that fit with 2 um enclosure
    nx, ny = int((x1 - x0 - 4 + 4) // 8), int((y1 - y0 - 4 + 4) // 8); assert nx > 0 and ny > 0
    for i in range(nx):
        for k in range(ny):
            x, y = (x0 + x1) / 2 + (i - (nx - 1) / 2) * 8, (y0 + y1) / 2 + (k - (ny - 1) / 2) * 8; m(ly, x - 2, y - 2, x + 2, y + 2, net)
SUPPLY = ("VSS", "VDD", "VMID", "VHV"); SHARED = SUPPLY + ("clk", "rst_n")
def pad(x, y, net, h=30.0): m("M3", x - h, y - h, x + h, y + h, net); rect(L["TOPPAD"], x - h + 3, y - h + 3, x + h - 3, y + h - 3)
def term(net, x, y, h, ly="M3"): terms.setdefault(net, []).append([x - h[0], y - h[1], x + h[0], y + h[1], ly])
def strap(x, y0, y1, net, w=20.0): m("M2", x - w, y0, x + w, y1, net)
for net, y in BUS.items(): m("M3", 300, y - 32, DIE_W - 300, y + 32, net)
def to_bus(x, y, net, h=30.0): strap(x, y - 20, BUS[net] + 20, net); vias("VIA2", x - 20, y - 20, x + 20, y + 20, net); vias("VIA2", x - 20, BUS[net] - 20, x + 20, BUS[net] + 20, net)
for d in dies:
    ox, oy = d["at"]; d["bumps"] = []
    for sig, px, py in d["pads"]:
        x, y = ox - px, oy + py; shared = sig in SHARED; net = sig if shared else (sig if d["name"] == "driver" else f"{d['name']}.{sig}")
        if re.fullmatch(r"(pdin|mod)\d?", sig): net = sig.replace("pdin", "pd").rstrip("0123") + str(d["port"]) + ("" if NL == 1 else "_" + sig[-1])
        if re.fullmatch(r"me\d", sig): net = "VDD" if d["port"] >> int(sig[2]) & 1 else "VSS"                # port number of the die, strapped
        d["bumps"].append((net, x, y)); pad(x, y, net); probes.append((net, x, y, "M3"))
        if d["name"] == "driver" and net in SUPPLY:
            if py == 2870 and abs(px) <= 80: to_bus(x, y, net); continue
            if net == "VDD" and abs(px) == 2870:                                                 # left and right: out on metal 3, then up on metal 2
                xs = x + math.copysign(200, x - ox); m("M3", x, y - 20, xs + math.copysign(20, x - ox), y + 20, net); to_bus(xs, y, net); continue
        elif net in SUPPLY and py > 0: to_bus(x, y, net); continue
        if (net, d["name"]) == ("VSS", "driver") or net in SUPPLY: term(net + "#%d" % len(probes), x, y, (20, 20)); continue
        term(net, x, y, (20, 20))
# ---------------------------------------------------------------- photonic side: electrodes, grounds, photodiodes
elec = lambda i: (lambda x, y, s: (sorted((x + s * H0, x + s * (H0 - 30 + ARM - 5))), y))(*cellbox[i])
cols = sorted({(round(elec(i)[0][0], 2), round(elec(i)[0][1], 2)) for i in range(nsw)}); assert len(cols) == 10
for i in range(len(cellbox)):
    (xa, xb), y = elec(i); net = f"drv[{i}]" if i < nsw else next(f"mod{a}" + ("" if NL == 1 else f"_{k}") for a in range(N) for k, c in enumerate(mods[a]) if c == i); term(net, (xa + xb) / 2, y, ((xb - xa) / 2 - 60, 24), "M2"); probes.append((net, (xa + xb) / 2, y, "M1"))
    for t in (+1, -1): probes.append(("VSS", (xa + xb) / 2, y + t * (U + 40), "M1"))
GB = sn(YT + 750); m("M3", 300, GB - 32, DIE_W - 300, GB + 32, "VSS"); gstr = []                  # ground bus between switch and ports, straps over every column of cells
for (xa, xb) in cols:
    xg = sn(xa + 300); ys = [elec(i)[1] for i in range(nsw) if abs(elec(i)[0][0] - xa) < 1]; strap(xg, min(ys) - U - 60, GB + 20, "VSS"); vias("VIA2", xg - 20, GB - 20, xg + 20, GB + 20, "VSS")
    for y in ys:
        for t in (+1, -1): vias("VIA1", xg - 20, y + t * (U + 40) - 20, xg + 20, y + t * (U + 40) + 20, "VSS")
for a in range(N):                                                                               # modulator grounds: one strap from the ground bus across the cell; photodiode: anode and cathode
    (xa, xb), y = elec(mods[a][0]); xg = sn(xa + 150); strap(xg, GB - 20, y + U + 62, "VSS"); vias("VIA2", xg - 20, GB - 20, xg + 20, GB + 20, "VSS")
    for c in mods[a]:
        y = elec(c)[1]
        for t in (+1, -1): vias("VIA1", xg - 20, y + t * (U + 40) - 20, xg + 20, y + t * (U + 40) + 20, "VSS")
    xv = sn(X0(a) + (4180 if NL == 1 else 2500)); ys_ = []
    for k, (x, y, lp) in enumerate(pds[a]):
        xm = x + lp / 2; pn = f"pd{a}" + ("" if NL == 1 else f"_{k}")
        for t, net in ((+1, pn), (-1, "VDD")): rect(L["M1"], xm - 40, y + t * 12, xm + 40, y + t * 72); probes.append((net, xm, y + t * 42, "M1"))   # bond areas of the photodiode (anode north, cathode south)
        term(pn, xm, y + 42, (30, 20), "M2"); vv = sn(y - 42); m("M3", xm - 32, vv - 10, xv + 20, vv + 10, "VDD")
        m("M2", xm - 32, vv - 20, xm + 32, vv + 20, "VDD"); vias("VIA1", xm - 32, vv - 20, xm + 32, vv + 20, "VDD"); vias("VIA2", xm - 32, vv - 10, xm + 32, vv + 10, "VDD")
        ys_.append(vv); vias("VIA2", xv - 20, vv - 10, xv + 20, vv + 10, "VDD")
    strap(xv, min(ys_) - 10, BUS["VDD"] + 20, "VDD"); vias("VIA2", xv - 20, BUS["VDD"] - 20, xv + 20, BUS["VDD"] + 20, "VDD")
    xg2 = sn(X0(a) + (4080 if NL == 1 else 2620)); strap(xg2, GB - 20, BUS["VSS"] + 20, "VSS")                          # ground up to the top bus between the modules
    for yb in (GB, BUS["VSS"]): vias("VIA2", xg2 - 20, yb - 20, xg2 + 20, yb + 20, "VSS")
# ---------------------------------------------------------------- bond pads along the top edge
bond = ["VSS", "VDD", "VMID", "VHV", "clk", "rst_n", "sen", "sdi", "sdo", "busy", *[f"host.{q}" + ("" if NL == 1 else str(k)) for q in ("tx_in", "rx_out") for k in range(NL)]] + [f"{p}.{q}" for q in (("err",) if NL == 1 else ("err", "busy")) for p in PORTS[1:5]] + [f"{p}.iref" + ("" if NL == 1 else str(k)) for p in PORTS[:5] for k in range(NL)] + [f"{q}{a}" + ("" if NL == 1 else f"_{k}") for a in (5, 6) for q in ("mod", "pd") for k in range(NL)] + ["VHV", "VMID", "VDD", "VSS"]
bp = []
for k, net in enumerate(bond):
    x = sn(DIE_W * (k + 0.5) / len(bond) if NL == 1 else 340 + (DIE_W - 680) * k / (len(bond) - 1))
    while net in SUPPLY and any(r[0] < x + 28 and r[2] > x - 28 and r[4] != net and r[3] > BUS["VHV"] - 100 for r in metal["M2"]): x += G0    # clear of the straps of other supplies
    pad(x, YB, net, 50.0); bp.append((net, x, YB)); probes.append((net, x, YB, "M3"))
    if net in SUPPLY: strap(x, BUS[net] - 20, YB + 20, net); vias("VIA2", x - 20, YB - 20, x + 20, YB + 20, net); vias("VIA2", x - 20, BUS[net] - 20, x + 20, BUS[net] + 20, net)
    else: term(net, x, YB, (40, 40))
# ---------------------------------------------------------------- route, draw
job = {"grid": G0, "nx": int(DIE_W // G0), "ny": int(DIE_H // G0), "edge": 60.0, "metal": {k: metal[k] for k in ("M2", "M3")}, "vias": [r[:4] for r in metal["VIA2"]], "terms": terms}
tmp = os.path.join(OUT, PRE + "_route_in.json"); json.dump(job, open(tmp, "w")); res = os.path.join(OUT, PRE + "_route_out.json")
subprocess.run(["julia", "--startup-file=no", "--project=" + os.path.expanduser("~/GITHUB/bsc_julia"), os.path.join(HERE, "route_metal.jl"), tmp, res], check=True)
rt = json.load(open(res)); assert not rt["failed"], rt["failed"]
fixed = {}
for k in ("M2", "M3"):
    for r in metal[k]: fixed.setdefault((k, r[4]), []).append(r)
for ly, x0, y0, x1, y1, net in rt["rects"]:
    m(ly, x0, y0, x1, y1, net)
    for r in fixed.get((ly, net), []):                                           # close a notch narrower than 4 um between a wire and its own pad
        gx, gy = max(r[0] - x1, x0 - r[2]), max(r[1] - y1, y0 - r[3])
        if 0 < gx < 4 and gy < 4: m(ly, min(x1, r[2]), y0, max(x0, r[0]), y1, net)
        if 0 < gy < 4 and gx < 4: m(ly, x0, min(y1, r[3]), x1, max(y0, r[1]), net)
if os.environ.get("PLANT"): r0 = next(r for r in metal["M3"] if r[4] == "drv[0]"); m("M2", r0[0] + 4, r0[1] - 400, r0[0] + 8, r0[3] + 400, "planted")
for ly, rs in metal.items():
    for r in rs: rect(L[ly], *r[:4])
rect(L["FLOORPLAN"], 0, 0, DIE_W, DIE_H); cell.add(gdstk.Label("EPIC chip, photonic interposer: PG(2,2) x 2 planes, 7 ports, VIRTUAL kit sp90v", (DIE_W / 2, DIE_H - 40), layer=L["TEXT"][0], texttype=L["TEXT"][1]))
cell.name = "epic_pic"; lib = gdstk.Library(unit=1e-6, precision=1e-9); lib.add(cell); lib.write_gds(os.path.join(OUT, PRE + "_pic.gds" if not os.environ.get("PLANT") else PRE + "_pic_planted.gds"))
if os.environ.get("PLANT"): sys.exit(0)
T = TECH["metal"]; wl = rt["length_um"]; cap = {n: v * 1e-3 * T["wire_capacitance_pF_per_mm"] for n, v in wl.items()}
info = {"die_um": [round2(DIE_W), round2(DIE_H)], "die_mm2": round2(DIE_W * DIE_H * 1e-6), "ports": PORTS, "mzi_cells": len(cellbox), "waveguide_crossings": stats["crossings"], "waveguide_length_mm": round2(stats["wg_len_um"] * 1e-3),
        "routed_nets": len(wl), "wire_mm": round2(sum(wl.values()) * 1e-3), "longest_drive_wire_mm": round2(max(v for n, v in wl.items() if n.startswith("drv")) * 1e-3),
        "largest_drive_wire_pF": round2(max(v for n, v in cap.items() if n.startswith("drv"))), "photodiode_wire_pF": {n: round2(v) for n, v in cap.items() if n.startswith("pd")}, "modulator_wire_pF": {n: round2(v) for n, v in cap.items() if n.startswith("mod")}, "filters": stats.get("filters", 0),
        "dies": [{k: d[k] for k in ("name", "gds", "top", "at", "half", "bumps")} for d in dies], "bond_pads": bp, "wire_um": wl}
json.dump(info, open(os.path.join(OUT, PRE + "_chip.json"), "w"), indent=1); json.dump(probes, open(os.path.join(OUT, PRE + "_probes.json"), "w"))
print(json.dumps({k: v for k, v in info.items() if k not in ("dies", "bond_pads", "wire_um")}, indent=1))
