#!/usr/bin/env python3
"""Transistor-level layout of one 10 V output stage of the driver die, SKY130, drawn with gdstk.

    python3 gen_hv_stage.py [OUTDIR]      -> hv_stage.gds, hv_stage_lvs.spice, hv_stage.json

The open SKY130 kit has no layout generator and no extraction for the 16 V extended-drain transistors
(g5v0d16v0) of hv_driver.spice, so this stage is a STACKED design on the 5 V / 10.5 V transistors
(g5v0d10v5) that the kit's KLayout DRC and LVS decks do know: every device keeps |Vgs|, |Vgd| and |Vds|
near 5 V because a cascode with its gate at VMID (5 V) sits between each switching device and the 10 V swing.

Cell frame: u along the die edge (-35..35), v radial from the inner slot edge (0..150). The four met5 power
rings of the die cross the slot at v = 10-30 (VSS), 40-60 (VDD), 70-90 (VMID), 100-120 (VHV); the cell brings
a met4 trunk under each and lands on it with via4. Input: met2+met3 patch at (0, 2). Output: met5 at v = 146-150.

Layout style: transistor fingers vertical, met1 rails horizontal (gate rail, source rail, body rail), drain on a
met2 bar across the device, met2 risers to met3 tracks in the channel between the n row and the p row.
"""
import gdstk, json, sys, os

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "out")
LAY = {"nwell": (64, 20), "diff": (65, 20), "tap": (65, 44), "poly": (66, 20), "licon": (66, 44), "li": (67, 20),
       "mcon": (67, 44), "met1": (68, 20), "via": (68, 44), "met2": (69, 20), "via2": (69, 44), "met3": (70, 20),
       "via3": (70, 44), "met4": (71, 20), "via4": (71, 44), "met5": (72, 20), "nsdm": (93, 44), "psdm": (94, 20),
       "npc": (95, 20), "hvi": (75, 20), "hvntm": (125, 20)}
SD, CP = 0.6, 0.4                     # source/drain length between gates, contact pitch
rects, labels = [], []
def g(v): return round(round(v / 0.005) * 0.005, 3)
def R(layer, x0, y0, x1, y1):
    rects.append((layer, g(min(x0, x1)), g(min(y0, y1)), g(max(x0, x1)), g(max(y0, y1))))

# ---------------------------------------------------------------- one transistor
def mos(kind, hv, W, Lg, nf, x0, v0, flip):
    """kind 'n'/'p'. Local frame: diff = [0,xw] x [0,W], gate bar above, source rail and body tap below.
    Not flipped: v = v0 + y (v0 = diff bottom). Flipped: v = v0 - (y + 2) (v0 = top of the tap)."""
    T = (lambda y: v0 - (y + 2.0)) if flip else (lambda y: v0 + y)
    def r(layer, xa, ya, xb, yb): R(layer, x0 + xa, T(ya), x0 + xb, T(yb))
    xw = nf * Lg + (nf + 1) * SD
    r("diff", 0, 0, xw, W)
    imp, timp = ("nsdm", "psdm") if kind == "n" else ("psdm", "nsdm")
    r(imp, -0.125, -0.125, xw + 0.125, W + 0.125)
    if hv and kind == "n": r("hvntm", -0.2, -0.2, xw + 0.2, W + 0.2)
    for i in range(nf):                                                       # gates and the bar that joins them
        xg = SD + i * (Lg + SD); r("poly", xg, -0.2, xg + Lg, W + 0.4)
    xb0, xb1 = SD - 0.1, xw - SD + 0.1
    if xb1 - xb0 < 0.6: m = (xb0 + xb1) / 2; xb0, xb1 = g(m - 0.3), g(m - 0.3) + 0.6
    r("poly", xb0, W + 0.4, xb1, W + 0.8); r("npc", xb0 - 0.1, W + 0.3, xb1 + 0.1, W + 0.9)
    n = max(1, int((xb1 - xb0 - 0.37) / 0.5 + 1e-9) + 1); s = g(xb0 + (xb1 - xb0 - ((n - 1) * 0.5 + 0.17)) / 2)
    for k in range(n):
        for l in ("licon", "mcon"): r(l, s + 0.5 * k, W + 0.515, s + 0.5 * k + 0.17, W + 0.685)
    r("li", s - 0.08, W + 0.475, s + 0.5 * (n - 1) + 0.25, W + 0.725)
    r("met1", 0, W + 0.45, xw, W + 0.75)                                      # gate rail
    nc = int((W - 0.41) / CP + 1e-9) + 1; span = (nc - 1) * CP + 0.17; off = g((W - span) / 2)
    for j in range(nf + 1):                                                   # source (even) and drain (odd) columns
        xc = j * (Lg + SD) + SD / 2
        for k in range(nc):
            for l in ("licon", "mcon"): r(l, xc - 0.085, off + CP * k, xc + 0.085, off + CP * k + 0.17)
        r("li", xc - 0.135, off - 0.08, xc + 0.135, off + span + 0.08)
        r("met1", xc - 0.15, -1.0 if j % 2 == 0 else off - 0.08, xc + 0.15, off + span + 0.08)
        if j % 2: r("via", xc - 0.075, W / 2 - 0.075, xc + 0.075, W / 2 + 0.075)
    r("met2", 0, W / 2 - 0.25, xw, W / 2 + 0.25)                              # drain bar
    r("met1", 0, -1.0, xw, -0.6)                                              # source rail
    r("tap", 0, -2.0, xw, -1.5); r(timp, -0.125, -2.125, xw + 0.125, -1.375)  # body tap and its rail
    nt = int((xw - 0.47) / CP + 1e-9) + 1; s = g((xw - ((nt - 1) * CP + 0.17)) / 2)
    for k in range(nt):
        for l in ("licon", "mcon"): r(l, s + CP * k, -1.835, s + CP * k + 0.17, -1.665)
    r("li", s - 0.08, -1.875, s + CP * (nt - 1) + 0.25, -1.625)
    r("met1", 0, -1.9, xw, -1.6)
    return {"x0": x0, "x1": g(x0 + xw), "G": g(T(W + 0.6)), "S": g(T(-0.8)), "B": g(T(-1.75)), "D": g(T(W / 2)),
            "lo": g(min(T(-2.0), T(W + 0.9))), "hi": g(max(T(-2.0), T(W + 0.9))), "dlo": g(min(T(0), T(W))), "dhi": g(max(T(0), T(W)))}

def cuts(layer, size, pitch, xc, yc, nx, ny):
    for i in range(nx):
        for j in range(ny):
            x = xc + (i - (nx - 1) / 2) * pitch; y = yc + (j - (ny - 1) / 2) * pitch
            R(layer, x - size / 2, y - size / 2, x + size / 2, y + size / 2)
VIA = {"met1": ("via", 0.15), "met2": ("via2", 0.2), "met3": ("via3", 0.2)}
ORDER = ["met1", "met2", "met3", "met4"]
def stack(xc, yc, lo, hi, n=2):
    """n x n cuts on every via layer from metal lo to metal hi, with 1.0 um (n=2) or 0.6 um (n=1) pads."""
    h = 0.5 if n == 2 else 0.3
    for l in ORDER[ORDER.index(lo):ORDER.index(hi) + 1]: R(l, xc - h, yc - h, xc + h, yc + h)
    for l in ORDER[ORDER.index(lo):ORDER.index(hi)]: cuts(VIA[l][0], VIA[l][1], 0.45, xc, yc, n, n)

# ---------------------------------------------------------------- the circuit: (name, kind, hv, W, L, nf, G, D, S, body)
NROW = [("LVN", "n", 0, 0.5, 0.15, 1, "in", "inb", "vss"),
        ("N1", "n", 1, 10, 0.5, 2, "in", "x1", "vss"), ("NC1", "n", 1, 10, 0.5, 2, "vmid", "al", "x1"),
        ("NC2", "n", 1, 10, 0.5, 2, "vmid", "bl", "x2"), ("N2", "n", 1, 10, 0.5, 2, "inb", "x2", "vss"),
        ("NO", "n", 1, 10, 0.5, 2, "inb", "y2", "vss"), ("NOC", "n", 1, 10, 0.5, 2, "vmid", "out", "y2")]
PROW = [("LVP", "p", 0, 1.0, 0.15, 1, "in", "inb", "vdd"),
        ("PC1", "p", 1, 5, 0.5, 2, "vmid", "al", "a"), ("P1", "p", 1, 1.0, 1.0, 1, "b", "a", "vhv"),
        ("P2", "p", 1, 1.0, 1.0, 1, "a", "b", "vhv"), ("PC2", "p", 1, 5, 0.5, 2, "vmid", "bl", "b"),
        ("PO", "p", 1, 10, 0.5, 2, "a", "y1", "vhv"), ("POC", "p", 1, 10, 0.5, 2, "vmid", "out", "y1")]
BODY = {"n": "vss", "LVP": "vdd", "p": "vhv"}
TRACKS = ["in", "inb", "x1", "x2", "y2", "al", "bl", "vmid", "out", "y1", "a", "b"]
X_LV, X_HV, GAP = -16.0, -9.0, 2.2
V_N = 8.0; VT0 = V_N + 10.8 + 1.5; TP = 1.2; V_P = VT0 + TP * (len(TRACKS) - 1) + 1.5 + 12.8
VT = {n: g(VT0 + TP * i) for i, n in enumerate(TRACKS)}

def place(row, v0, flip, xhv):
    x = X_LV; devs = {}
    for (nm, kind, hv, W, Lg, nf, G, D, S) in row:
        if hv and x < xhv: x = xhv
        d = mos(kind, hv, W, Lg, nf, x, v0, flip); d.update(net={"G": G, "D": D, "S": S}, kind=kind, hv=hv, W=W, L=Lg, nf=nf)
        devs[nm] = d; x = d["x1"] + GAP
    return devs
def risers(devs):
    out = []
    for nm, d in devs.items():
        body = BODY.get(nm, BODY[d["kind"]])
        out.append((d["net"]["G"], g(d["x0"] + 0.3), d["G"], "met1"))
        out.append((d["net"]["D"], g(d["x1"] - 0.3), d["D"], "met2"))
        if d["net"]["S"] != body: out.append((d["net"]["S"], g(d["x0"] - 0.8), d["S"], "met1"))
    return out
def clash(rs):
    sp = lambda r: (min(r[2], VT[r[0]]) - 0.25, max(r[2], VT[r[0]]) + 0.25)          # a riser runs from its terminal to its track
    return [(a, b) for i, a in enumerate(rs) for b in rs[i + 1:] if a[0] != b[0] and abs(a[1] - b[1]) < 0.6
            and sp(a)[0] < sp(b)[1] + 0.3 and sp(b)[0] < sp(a)[1] + 0.3]

xp = X_HV                                   # shift the p row until no two risers of different nets that pass each other are closer than 0.6 um
while True:
    mark = len(rects); N = place(NROW, V_N, False, X_HV); P = place(PROW, V_P, True, xp); rs = risers(N) + risers(P)
    if not clash(rs): break
    del rects[mark:]; xp = g(xp + 0.1); assert xp < X_HV + 4
for devs in (N, P):                         # source: tie to the body rail, or a 1.1 um extension for its riser
    for nm, d in devs.items():
        if d["net"]["S"] == BODY.get(nm, BODY[d["kind"]]):
            R("met1", d["x0"] - 1.0, d["S"] - 0.2, d["x0"], d["S"] + 0.2); R("met1", d["x0"] - 1.0, d["B"] - 0.15, d["x0"], d["B"] + 0.15)
            R("met1", d["x0"] - 1.0, d["B"], d["x0"] - 0.6, d["S"])
        else: R("met1", d["x0"] - 1.1, d["S"] - 0.2, d["x0"], d["S"] + 0.2)
ext = {}
for net, x, v, lay in rs:                   # risers: met2 from the terminal to the track, via2 onto the met3 track
    t = VT[net]; R("met2", x - 0.15, min(v, t) - 0.25, x + 0.15, max(v, t) + 0.25)
    if lay == "met1": R("via", x - 0.075, v - 0.075, x + 0.075, v + 0.075)
    R("via2", x - 0.1, t - 0.1, x + 0.1, t + 0.1); a, b = ext.get(net, (x, x)); ext[net] = (min(a, x), max(b, x))
ext["in"] = (-18.5, ext["in"][1]); ext["out"] = (min(ext["out"][0], 0.0), max(ext["out"][1], 0.0)); ext["vmid"] = (ext["vmid"][0], 21.5)
for net, (a, b) in ext.items(): R("met3", a - 0.4, VT[net] - 0.2, b + 0.4, VT[net] + 0.2)

hvn = [d for d in N.values() if d["hv"]]; hvp = [d for d in P.values() if d["hv"]]; lvp = P["LVP"]
nw = (min(d["x0"] for d in hvp) - 0.5, min(d["dlo"] for d in hvp) - 0.5, max(d["x1"] for d in hvp) + 0.5, V_P + 0.5)
R("nwell", *nw); R("nwell", lvp["x0"] - 0.4, lvp["dlo"] - 0.4, lvp["x1"] + 0.4, V_P + 0.4)
R("hvi", min(nw[0], hvn[0]["x0"]) - 1.0, V_N - 2.0 - 1.0, max(nw[2], hvn[-1]["x1"]) + 1.0, nw[3] + 1.0)

# ---------------------------------------------------------------- body rails, power trunks, input and output
def via4s(xc, va, vb):
    k = int((vb - va - 0.8) / 1.6); v = va + (vb - va - (k * 1.6 + 0.8)) / 2
    for j in range(k + 1):
        for dx in (-0.8, 0.8): R("via4", xc + dx - 0.4, v + 1.6 * j, xc + dx + 0.4, v + 1.6 * j + 0.8)
def trunk(net, xc, v_from, ring):
    R("met4", xc - 1.5, min(v_from - 0.5, ring[0]), xc + 1.5, ring[1]); via4s(xc, ring[0] + 0.6, ring[1] - 0.6)
    R("met5", xc - 2.0, ring[0], xc + 2.0, ring[1]); labels.append((net, "met4", xc, ring[0] + 1.0))
RING = {"vss": (10, 30), "vdd": (40, 60), "vmid": (70, 90), "vhv": (100, 120)}
bn = N["LVN"]["B"]; bp = P["LVP"]["B"]
R("met1", -28.0, bn - 0.15, hvn[-1]["x1"], bn + 0.15); stack(-27.5, bn, "met1", "met4"); trunk("vss", -27.5, bn, RING["vss"])
R("met1", -23.0, bp - 0.15, lvp["x1"], bp + 0.15); stack(-22.5, bp, "met1", "met4"); trunk("vdd", -22.5, bp, RING["vdd"])
R("met1", hvp[0]["x0"] - 1.0, bp - 0.15, 27.0, bp + 0.15); stack(26.5, bp, "met1", "met4"); trunk("vhv", 26.5, bp, RING["vhv"])
stack(21.5, VT["vmid"], "met3", "met4"); trunk("vmid", 21.5, VT["vmid"], RING["vmid"])
stack(0.0, VT["out"], "met3", "met4"); R("met4", -1.5, VT["out"] - 0.5, 1.5, 149.6)             # output trunk to the pad strip
for dv in (146.6, 148.2):
    for dx in (-0.8, 0.8): R("via4", dx - 0.4, dv, dx + 0.4, dv + 0.8)
R("met5", -4.0, 146.0, 4.0, 150.0); labels.append(("out", "met4", 0.0, 140.0))
R("met2", -1.0, 1.0, 1.0, 3.0); R("met3", -1.0, 1.0, 1.0, 3.0); cuts("via2", 0.2, 0.45, 0.0, 2.0, 2, 2)   # input patch
R("met3", -18.7, 1.8, 0.0, 2.2); R("met3", -18.7, 1.8, -18.3, VT["in"] + 0.2); labels.append(("in", "met3", 0.0, 2.0))

# ---------------------------------------------------------------- write
lib = gdstk.Library(unit=1e-6, precision=1e-9); cell = lib.new_cell("hv_stage")
for (l, a, b, c, d) in rects: cell.add(gdstk.rectangle((a, b), (c, d), layer=LAY[l][0], datatype=LAY[l][1]))
for (t, l, x, y) in labels: cell.add(gdstk.Label(t, (x, y), layer=LAY[l][0], texttype=5))
os.makedirs(OUT, exist_ok=True); lib.write_gds(os.path.join(OUT, "hv_stage.gds"))

MODEL = {("n", 0): "sky130_fd_pr__nfet_01v8", ("p", 0): "sky130_fd_pr__pfet_01v8",
         ("n", 1): "sky130_fd_pr__nfet_g5v0d10v5", ("p", 1): "sky130_fd_pr__pfet_g5v0d10v5"}
here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "hv_stage_lvs.spice"), "w") as f:          # total width per transistor (the LVS deck merges fingers)
    f.write("* stacked 10 V output stage (written by gen_hv_stage.py)\n.subckt hv_stage in out vdd vmid vhv vss\n")
    for devs in (N, P):
        for nm, d in devs.items():
            f.write(f"M{nm} {d['net']['D']} {d['net']['G']} {d['net']['S']} {BODY.get(nm, BODY[d['kind']])} {MODEL[(d['kind'], d['hv'])]} W={d['W'] * d['nf']}u L={d['L']}u\n")
    f.write(".ends\n")
xs = [r[1] for r in rects] + [r[3] for r in rects]; ys = [r[2] for r in rects] + [r[4] for r in rects]
info = {"cell": "hv_stage", "bbox_um": [min(xs), min(ys), max(xs), max(ys)], "rectangles": len(rects), "p_row_x": xp,
        "tracks_v": VT, "devices": {nm: {"model": MODEL[(d["kind"], d["hv"])], "W_um": d["W"] * d["nf"], "L_um": d["L"], "fingers": d["nf"], **d["net"]}
                                    for devs in (N, P) for nm, d in devs.items()},
        "active_bbox_um": [X_LV - 1.1, V_N - 2.0, max(d["x1"] for d in list(N.values()) + list(P.values())), V_P]}
json.dump(info, open(os.path.join(OUT, "hv_stage.json"), "w"), indent=1)
print(json.dumps({k: info[k] for k in ("bbox_um", "rectangles", "p_row_x", "active_bbox_um")}))
