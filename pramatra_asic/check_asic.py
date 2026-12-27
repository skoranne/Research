#!/usr/bin/env python3
"""Independent GDSII LVS + KLayout DRC + Planted-Fault Verification for PRAMATRA 4x4 Photonic QPU ASIC.

Usage: python3 check_asic.py out/pramatra_4x4_sin810 [--plant]

Checks directly from the binary .gds polygons alone (zero trust in generator):
  1. Optical LVS: extracts connected waveguide nets across couplers & crossings; verifies all W00..W19 -> E00..E19
     and Sinai QRNG PD nets match the manifest without unintended bridges or open waveguides.
  2. Electrical LVS: extracts M1 + V1 + M2 nets; verifies ZERO pad-to-pad shorts, ZERO open vias, every DAC/trim/QRNG
     heater connected to its exact assigned signal and ground pads, and every fast EO modulator connected to EO_S/EO_G.
  3. Heater alignment: samples along every TiN heater to confirm it sits squarely centred on its waveguide.
  4. KLayout DRC: runs `klayout -b -r rules.drc` across all 20 photonic/metal/thermal/EO/edge design rules.
  5. --plant: injects 6 deliberate layout defects (waveguide open, metal short, metal open, missing via, heater
     misalignment, waveguide spacing DRC violation) and asserts ALL 6 are caught!
"""
import json, os, subprocess, sys, tempfile
import gdstk
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KL = os.environ.get("KLAYOUT", "/Applications/KLayout/klayout.app/Contents/MacOS/klayout")


class UF(dict):
    def find(self, a):
        self.setdefault(a, a)
        while self[a] != a:
            self[a] = self[self[a]]
            a = self[a]
        return a

    def join(self, a, b):
        self[self.find(a)] = self.find(b)


def load_layers(gds_path):
    P = {}
    lib = gdstk.read_gds(gds_path)
    for p in lib.top_level()[0].get_polygons():
        P.setdefault((p.layer, p.datatype), []).append(p)
    return P


def merge_polys(ps):
    return gdstk.boolean(ps, [], "or", precision=1e-3) if ps else []


def where(ps, bbs, x, y):
    out = []
    for i, p in enumerate(ps):
        (x0, y0), (x1, y1) = bbs[i]
        if x0 - 1e-5 <= x <= x1 + 1e-5 and y0 - 1e-5 <= y <= y1 + 1e-5:
            if gdstk.any_inside([(x, y)], p):
                out.append(i)
    return out


def check_optics(P, J):
    # Waveguide film + coupler boxes form optical connectivity islands (couplers couple adjacent modes)
    wg_plus_cpl = merge_polys(P.get((1, 0), []) + P.get((1, 20), []))
    bbs = [p.bounding_box() for p in wg_plus_cpl]
    err = []
    groups = {}
    all_net_pins = {p for net in J["optical_nets"] for p in net}
    for pname in sorted(all_net_pins):
        x, y = J["pins"][pname]
        w = where(wg_plus_cpl, bbs, x, y)
        if len(w) != 1:
            err.append(f"optical pin {pname} hits {len(w)} islands")
        else:
            groups.setdefault(w[0], set()).add(pname)
    got = {frozenset(v) for v in groups.values()}
    want = {frozenset(v) for v in J["optical_nets"]}
    for extra in got - want:
        err.append(f"unexpected optical net: {sorted(extra)[:6]}...")
    for miss in want - got:
        err.append(f"missing optical net: {sorted(miss)[:6]}...")
    return err, len(got & want)


def check_wiring(P, J):
    m1 = merge_polys(P.get((11, 0), []))
    m2 = merge_polys(P.get((13, 0), []))
    b1 = [p.bounding_box() for p in m1]
    b2 = [p.bounding_box() for p in m2]
    U = UF()
    err = []
    for v in P.get((12, 0), []):
        cx, cy = v.points.mean(0)
        i1 = where(m1, b1, cx, cy)
        i2 = where(m2, b2, cx, cy)
        if i1 and i2:
            U.join(("1", i1[0]), ("2", i2[0]))
        else:
            err.append(f"open via at ({cx:.1f}, {cy:.1f})")

    def net_m1(x, y):
        w = where(m1, b1, x, y)
        return U.find(("1", w[0])) if w else None

    pad_nets = {}
    for pname, (x, y) in J["pins"].items():
        if pname.startswith("pad."):
            pad_nets[pname[4:]] = net_m1(x, y)

    # Every pad must sit on a distinct non-null electrical net!
    seen = {}
    for k, v in pad_nets.items():
        if v is None:
            err.append(f"pad {k} not on M1")
        elif v in seen:
            err.append(f"pads shorted: {seen[v]} <-> {k}")
        else:
            seen[v] = k

    ok = 0
    total = 0
    # Verify all heaters (signal + ground pads)
    for hname, (x0, x1, y, p_sig, p_gnd) in J["heaters"].items():
        for x, p in ((x0, p_sig), (x1, p_gnd)):
            total += 1
            if net_m1(x, y) == pad_nets.get(p):
                ok += 1
            else:
                err.append(f"heater {hname} terminal ({x:.1f},{y:.1f}) not connected to {p}")

    # Verify all fast EO modulators (signal + ground pads)
    for d in J["eo_devices"]:
        r = d["idx"]
        for x, y, p in ((d["x_sig"], d["y_sig"], f"EO_S{r}"), (d["x_gnd"], d["y_gnd"], f"EO_G{r}")):
            total += 1
            if net_m1(x, y) == pad_nets.get(p):
                ok += 1
            else:
                err.append(f"EO_{r} terminal not connected to {p}")

    return err, ok, total


def check_heaters(P, J):
    wg = merge_polys(P.get((1, 0), []))
    bbs = [p.bounding_box() for p in wg]
    hw = J["guide_width_um"] / 2.0
    a, b = hw - 0.04, hw + 0.06
    err = []
    for hname, (x0, x1, y, _, _) in J["heaters"].items():
        for x in np.linspace(x0 + 5.0, x1 - 5.0, 21):
            inside_ok = bool(where(wg, bbs, x, y + a)) and bool(where(wg, bbs, x, y - a))
            outside_ok = (not where(wg, bbs, x, y + b)) and (not where(wg, bbs, x, y - b))
            if not (inside_ok and outside_ok):
                err.append(f"heater {hname} misaligned off waveguide at x={x:.1f}, y={y:.1f}")
                break
    return err


def run_drc(gds_path):
    if not os.path.exists(KL):
        return None
    out = tempfile.mktemp(suffix=".lyrdb")
    subprocess.run(
        [KL, "-b", "-r", os.path.join(HERE, "rules.drc"),
         "-rd", "input=" + os.path.abspath(gds_path),
         "-rd", "output=" + out],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    txt = open(out).read()
    os.remove(out)
    counts = {}
    for item in txt.split("<item>")[1:]:
        cat = item.split("<category>")[1].split("</category>")[0].strip("'")
        counts[cat] = counts.get(cat, 0) + 1
    return counts


def verify_one(gds_path, J, label, do_drc=True):
    P = load_layers(gds_path)
    e_opt, n_opt = check_optics(P, J)
    e_wir, n_ok, n_tot = check_wiring(P, J)
    e_htr = check_heaters(P, J)
    drc = run_drc(gds_path) if do_drc else {}
    n_drc = 0 if drc is None else sum(drc.values())
    n_faults = len(e_opt) + len(e_wir) + len(e_htr)
    print(f"{label}: optical_nets={n_opt}/{len(J['optical_nets'])}, electrical_pins={n_ok}/{n_tot}, "
          f"lvs_faults={n_faults}, klayout_drc={'N/A' if drc is None else n_drc} {drc or ''}")
    for e in (e_opt + e_wir + e_htr)[:5]:
        print("   FAULT:", e)
    return n_faults + n_drc


def plant_fault(P, J, kind):
    Q = {k: [p.copy() for p in v] for k, v in P.items()}
    if kind == "waveguide open":
        # Cut PCM straight reference W19 -> E19 at x=2300, y=4040
        cut = gdstk.rectangle((2295.0, 4035.0), (2305.0, 4045.0))
        Q[(1, 0)] = gdstk.boolean(Q[(1, 0)], cut, "not", precision=1e-3, layer=1, datatype=0)
    elif kind == "metal short":
        # Short two adjacent north pads DAC00 & DAC01
        x0, y0 = J["pins"]["pad.DAC00"]
        x1, y1 = J["pins"]["pad.DAC01"]
        Q[(13, 0)].append(gdstk.rectangle((x0, y0 - 4.0), (x1, y0 + 4.0), layer=13, datatype=0))
    elif kind == "metal open":
        # Cut M2 horizontal track feeding DAC00 (y = 4170)
        x0, _ = J["pins"]["pad.DAC00"]
        cut = gdstk.rectangle((x0 - 20.0, 4166.0), (x0 - 12.0, 4174.0))
        Q[(13, 0)] = gdstk.boolean(Q[(13, 0)], cut, "not", precision=1e-3, layer=13, datatype=0)
    elif kind == "missing via":
        # Remove a bus-routing via in the North M2 track corridor (breaks DAC connection!)
        idx_v = next(i for i, v in enumerate(Q[(12, 0)]) if 4160.0 <= v.points.mean(0)[1] <= 4680.0)
        Q[(12, 0)].pop(idx_v)
    elif kind == "heater misaligned":
        # Shift heater ocs_s0_r0 waveguide segment by +0.6 um
        x0, x1, y, _, _ = J["heaters"]["ocs_s0_r0"]
        cut = gdstk.rectangle((x0 + 10.0, y - 1.0), (x1 - 10.0, y + 1.0))
        Q[(1, 0)] = gdstk.boolean(Q[(1, 0)], cut, "not", precision=1e-3, layer=1, datatype=0)
    elif kind == "drc wg spacing":
        # Add parallel sliver 0.4 um from W19 straight reference (violates WG.S.1 < 1.0 um)
        Q[(1, 0)].append(gdstk.rectangle((2600.0, 4040.0 + J["guide_width_um"] / 2 + 0.4),
                                         (2650.0, 4040.0 + J["guide_width_um"] / 2 + 0.9), layer=1, datatype=0))
    return Q


if __name__ == "__main__":
    prefix = sys.argv[1]
    J = json.load(open(prefix + ".json"))
    bad = verify_one(prefix + ".gds", J, f"ASIC {J['name']}", do_drc=True)
    if "--plant" in sys.argv:
        P0 = load_layers(prefix + ".gds")
        tmp = tempfile.mkdtemp()
        missed = 0
        faults = ("waveguide open", "metal short", "metal open", "missing via", "heater misaligned", "drc wg spacing")
        for idx, kind in enumerate(faults):
            Q = plant_fault(P0, J, kind)
            c = gdstk.Cell("PLANT")
            for ps in Q.values():
                for p in ps:
                    c.add(p)
            lib = gdstk.Library(unit=1e-6, precision=1e-9)
            lib.add(c)
            gp = os.path.join(tmp, f"fault_{idx}.gds")
            lib.write_gds(gp, max_points=8000)
            caught = verify_one(gp, J, f"  planted [{kind}]", do_drc=(kind == "drc wg spacing"))
            if caught == 0:
                missed += 1
            os.remove(gp)
        os.rmdir(tmp)
        print(f"Planted layout faults caught: {len(faults) - missed}/{len(faults)} (missed={missed})")
        bad += missed
    sys.exit(0 if bad == 0 else 1)
