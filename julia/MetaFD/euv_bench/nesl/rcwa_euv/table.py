#!/usr/bin/env python3
"""table.py -- RESULTS.md table from results/runs_<host>.csv and results/cublas_<host>.csv.
Latest row per (kernel, n, b, runtime); time = best of the driver's two timed calls, in ms."""
import csv, glob, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
fix = sys.argv[1] if len(sys.argv) > 1 else "@fix"
R = {}
for f in glob.glob(os.path.join(HERE, "results", "runs_*.csv")):
    for r in csv.DictReader(open(f)):
        R[(r["kernel"], int(r["n"]), int(r["b"]), r["rt"])] = r
C = {}
for f in glob.glob(os.path.join(HERE, "results", "cublas_*.csv")):
    for r in csv.DictReader(open(f)):
        C[(r["kernel"], int(r["n"]), int(r["b"]), r["mode"])] = r
def t(k):
    r = R.get(k)
    if not r: return None, None
    if r["rc"] != "0" or not r["tr"]: return "fail", r
    return min(float(r["tw"]), float(r["tr"])) * 1e3, r
def cell(k, gf=True):
    v, r = t(k)
    if v is None: return "—"
    if v == "fail": return "**fails**" if "match" not in r["relerr"] else "fails"
    g = f" ({float(r['gfs']) * float(r['tr']) / v:.2f})" if gf and r["gfs"] else ""
    return f"{v:.3g}{g}"
def path(k):
    r = R.get(k)
    if not r or r["rc"] != "0": return ""
    p = []
    if int(r["emu"] or 0): p.append(f"{r['emu']} emu")
    if int(r["jit"] or 0): p.append(f"{r['jit']} jit")
    if int(r["tile"] or 0): p.append(f"{r['tile']} tile")
    if r["reject"] not in ("", "-"): p.append("rej " + r["reject"])
    return ", ".join(p)
keys = sorted({k[:3] for k in R}, key=lambda k: (["stack", "rmm", "zmulf", "zmul4", "bmm", "bzmul4", "star", "slabfile", "slab"].index(k[0]), k[1]))
print("| kernel | 2N | batch | CPU | GPU strict | GPU fp64 before | GPU int8 before | GPU fp64 after | GPU int8 after | int8 path after | cuBLAS native | cuBLAS emulated | relerr (int8 after) |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for k in keys:
    ok = lambda q: q in R and R[q]["rc"] == "0"
    cpu = cell(k + ("cpu" + fix,)) if ok(k + ("cpu" + fix,)) or not ok(k + ("cpu",)) else cell(k + ("cpu",))
    st = cell(k + ("gpu-strict" + fix,)) if ok(k + ("gpu-strict" + fix,)) or not ok(k + ("gpu-strict",)) else cell(k + ("gpu-strict",))
    cn = C.get(k + ("cublas-native",)); ce = C.get(k + ("cublas-emu",))
    f = lambda c: f"{float(c['t_ms']):.3g} ({float(c['gflops']) / 1e3:.2f} TF/s)" if c else "—"
    ra = R.get(k + ("gpu-int8" + fix,))
    print(f"| {k[0]} | {k[1]} | {k[2]} | {cpu} | {st} | {cell(k + ('gpu-fp64',))} | {cell(k + ('gpu-int8',))} | "
          f"{cell(k + ('gpu-fp64' + fix,))} | {cell(k + ('gpu-int8' + fix,))} | {path(k + ('gpu-int8' + fix,))} | {f(cn)} | {f(ce)} | {ra['relerr'] if ra else ''} |")
