"""Shared helpers for the Python solver runners of MetaFD Studio (gui/jobs/run_*.py).

    import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
    from solver_common import *
    job, out = load_job()
    R = new_result(job)
    ... R["metrics"]["R"] = 0.1; note(R, "..."); warn(R, "...")
    finish(R, out)

Structure conversion mirrors gui/jobs/lib/structure_rcwa.jl (rcwa_model / feature_rects / material_eps) so that the
Python solvers (FMMAX, MEEP, Palace) see exactly the geometry and materials the Julia RCWA sees.
Lengths in um, lab frame of src/spdc.jl (x, y in plane, z = depth from the superstrate into the substrate).
"""
import json, math, os, sys, time, traceback, cmath, socket

T0 = time.time()
C0 = 299_792_458.0
EPS0 = 8.8541878128e-12
CEPS = C0 * EPS0
HBAR_EV = 6.582119569e-16


# ---------------------------------------------------------------- job I/O
def load_job():
    if len(sys.argv) < 3:
        raise SystemExit("usage: run_X.py job.json result.json")
    with open(sys.argv[1]) as f:
        job = json.load(f)
    return job, sys.argv[2]


def params(job):
    return job.get("params") or {}


def param(job, k, default):
    v = params(job).get(k, None)
    if v is None or v == "":
        return default
    if isinstance(default, bool):
        return v if isinstance(v, bool) else str(v).lower() in ("1", "true", "yes", "on")
    if isinstance(default, int):
        return int(round(float(v)))
    if isinstance(default, float):
        return float(v)
    return v


def new_result(job):
    return {"solver": job.get("solver", "?"), "ok": True, "node": job.get("node", "?"), "host": socket.gethostname(),
            "metrics": {}, "notes": [], "warnings": [], "params": params(job)}


def note(R, s):
    R["notes"].append(s); print("[note]", s, flush=True)


def warn(R, s):
    R["warnings"].append(s); print("[warning]", s, flush=True)


def progress(*a):
    print("[%7.1fs]" % (time.time() - T0), *a, flush=True)


def _clean(x):
    if isinstance(x, float):
        return x if math.isfinite(x) else None
    if isinstance(x, complex):
        return {"re": _clean(x.real), "im": _clean(x.imag)}
    if isinstance(x, dict):
        return {str(k): _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if hasattr(x, "tolist"):
        return _clean(x.tolist())
    if hasattr(x, "item"):
        return _clean(x.item())
    return x


def finish(R, out):
    R["timing_s"] = time.time() - T0
    tmp = out + ".tmp"
    with open(tmp, "w") as f:
        json.dump(_clean(R), f)
    os.replace(tmp, out)
    print("[done] result written: %s (%.1f s)" % (out, R["timing_s"]), flush=True)


def run_job(body):
    """body(job, R) -> None; result.json is always written (ok = false on an exception)."""
    job, out = load_job()
    R = new_result(job)
    try:
        body(job, R)
        finish(R, out)
    except BaseException as e:      # noqa: BLE001 - always leave a result behind
        traceback.print_exc()
        R["ok"] = False
        R["error"] = "%s: %s" % (type(e).__name__, e)
        warn(R, "runner error: " + R["error"][:2000])
        finish(R, out)
        sys.exit(1)


def reexec_with(module, candidates):
    """If `module` cannot be imported, re-exec this script with the first interpreter in `candidates` that has it."""
    try:
        __import__(module)
        return
    except ImportError:
        pass
    if os.environ.get("MSTUDIO_REEXEC") == module:
        raise SystemExit("python module %s not importable by %s" % (module, sys.executable))
    for c in candidates:
        c = os.path.expanduser(c)
        if os.path.isfile(c) and os.access(c, os.X_OK):
            os.environ["MSTUDIO_REEXEC"] = module
            print("[studio] re-exec with %s (has %s)" % (c, module), flush=True)
            os.execv(c, [c] + sys.argv)
    raise SystemExit("python module %s not found (tried %s)" % (module, ", ".join(candidates)))


# ---------------------------------------------------------------- materials (lambda in um -> (exx, eyy, ezz))
def n_ln(lam, axis):
    BC = ((2.9804, 0.02047), (0.5981, 0.0666), (8.9543, 416.08)) if axis == "e" else \
         ((2.6734, 0.01764), (1.2290, 0.05914), (12.614, 474.6))
    return math.sqrt(1 + sum(B * lam ** 2 / (lam ** 2 - C) for B, C in BC))


def n_sio2(lam):
    l2 = lam ** 2
    return math.sqrt(1 + 0.6961663 * l2 / (l2 - 0.0684043 ** 2) + 0.4079426 * l2 / (l2 - 0.1162414 ** 2)
                     + 0.8974794 * l2 / (l2 - 9.896161 ** 2))


def _omega(lam):
    return 2 * math.pi * C0 / (lam * 1e-6)


def eps_si(lam):
    w0 = 6.6e15; w = _omega(lam)
    return complex(1 + 10.87 * w0 ** 2 / (w0 ** 2 - w ** 2))


def eps_sin(lam):
    return complex(1 + 3.0249 * lam ** 2 / (lam ** 2 - 0.1353406 ** 2) + 40314 * lam ** 2 / (lam ** 2 - 1239.842 ** 2))


def eps_tio2(lam):
    return complex(5.913 + 0.2441 / (lam ** 2 - 0.0803))


def eps_au(lam):
    wp = 9.0 / HBAR_EV; g = 0.035 / HBAR_EV; w = _omega(lam)
    return 1 - wp ** 2 / (w * (w + 1j * g))


def eps_ito(lam):
    wp = 1.93 / HBAR_EV; g = 0.11 / HBAR_EV; w = _omega(lam)
    return 3.91 - wp ** 2 / (w * (w + 1j * g))


def caxis_index(s):
    c = str((s.get("crystal") or {}).get("c_axis", "y")).lower()
    return 0 if c == "x" else 2 if c == "z" else 1


def is_ln(m):
    return not isinstance(m, dict) and str(m).lower() in ("linbo3", "ln", "lithium niobate")


def material_eps(m, s):
    """-> function lam -> (exx, eyy, ezz) complex, as StructureRCWA.material_eps."""
    if isinstance(m, dict):
        if "eps" in m:
            e = m["eps"]
            v = [complex(x) for x in e] if isinstance(e, (list, tuple)) else [complex(e)] * 3
            return lambda lam: tuple(v)
        if "n" in m:
            e = complex(float(m["n"]) ** 2)
            return lambda lam: (e, e, e)
        raise ValueError('material dict needs "n" or "eps"')
    name = str(m).lower()

    def iso(f):
        return lambda lam: (f(lam),) * 3
    if name in ("air", "vacuum"):
        return lambda lam: (1 + 0j, 1 + 0j, 1 + 0j)
    if name in ("sio2", "silica", "glass"):
        return iso(lambda lam: complex(n_sio2(lam) ** 2))
    if is_ln(name):
        ax = caxis_index(s)
        Q = s.get("loss_Q")
        fac = 1 + 1j / float(Q) if isinstance(Q, (int, float)) and math.isfinite(Q) and Q > 0 else 1

        def f(lam):
            o = complex(n_ln(lam, "o") ** 2) * fac; e = complex(n_ln(lam, "e") ** 2) * fac
            return tuple(e if i == ax else o for i in range(3))
        return f
    tab = {"si": eps_si, "sin": eps_sin, "si3n4": eps_sin, "tio2": eps_tio2, "au": eps_au, "gold": eps_au, "ito": eps_ito}
    if name in tab:
        return iso(tab[name])
    raise ValueError("unknown material %r" % m)


def chi2_lab(s):
    """chi[i][j][k] (pm/V, chi = 2d) of 3m LiNbO3 in the lab frame (as StructureRCWA.chi2_lab)."""
    cr = s.get("crystal") or {}
    d33 = float(cr.get("d33_pm_V", 25.2)); d31 = float(cr.get("d31_pm_V", 4.4)); d22 = float(cr.get("d22_pm_V", 2.1))
    dc = [[[0.0] * 3 for _ in range(3)] for _ in range(3)]

    def st(i, j, k, v):
        for p in {(j, k), (k, j)}:
            dc[i][p[0]][p[1]] = v
    X, Y, Z = 0, 1, 2
    st(Z, Z, Z, d33); st(Z, X, X, d31); st(Z, Y, Y, d31); st(X, X, Z, d31); st(Y, Y, Z, d31)
    st(Y, Y, Y, d22); st(Y, X, X, -d22); st(X, X, Y, -d22)
    ax = caxis_index(s)
    lab = (2, 0, 1) if ax == 1 else (0, 1, 2) if ax == 2 else (1, 2, 0)
    chi = [[[0.0] * 3 for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                chi[lab[i]][lab[j]][lab[k]] = 2 * dc[i][j][k]
    return chi


# ---------------------------------------------------------------- geometry (mirror of structure_rcwa.jl)
def period_of(p):
    P = p.get("period_um", [1.0, 1.0])
    if isinstance(P, (list, tuple)):
        return float(P[0]), float(P[1] if len(P) > 1 else P[0])
    return float(P), float(P)


def pattern_dim(t):
    return 1 if t in ("grating", "dimer_grating") else 2 if t in ("pillar_array", "nanodisk_array", "metalens") else 0


def feature_rects(p, Lx, Ly):
    t = str(p.get("type", "none"))
    num = lambda k, d: float(p.get(k, d) if p.get(k) is not None else d)
    if t == "grating":
        w = min(max(num("fill", 0.5), 0), 1) * Lx
        return [(Lx / 2 - w / 2, Lx / 2 + w / 2, 0.0, Ly)]
    if t == "dimer_grating":
        f = min(max(num("fill", 0.7), 0), 1); a = min(max(num("alpha", 0.15), 0), 1)
        w1 = f * Lx / 2; w2 = f * (1 - a) * Lx / 2
        return [(Lx / 4 - w1 / 2, Lx / 4 + w1 / 2, 0.0, Ly), (3 * Lx / 4 - w2 / 2, 3 * Lx / 4 + w2 / 2, 0.0, Ly)]
    if t in ("pillar_array", "nanodisk_array", "metalens"):
        w = num("w_um", 0.4); d = w if t == "nanodisk_array" else num("d_um", w)
        shape = "circle" if t == "nanodisk_array" else str(p.get("shape", "square"))
        w = min(w, Lx * 0.999); d = min(d, Ly * 0.999)
        cx, cy = Lx / 2, Ly / 2
        if shape in ("circle", "ellipse", "disk"):
            r = []; nst = 10
            for k in range(nst):
                y1 = cy - d / 2 + k * d / nst; y2 = y1 + d / nst; yc = (y1 + y2) / 2 - cy
                hw = w / 2 * math.sqrt(max(0.0, 1 - (2 * yc / d) ** 2))
                r.append((cx - hw, cx + hw, y1, y2))
            return r
        return [(cx - w / 2, cx + w / 2, cy - d / 2, cy + d / 2)]
    return []


def model(s):
    """Structure document -> dict(Lx, Ly, dim, sup, sub, layers=[dict(d, bg, nl, rects=[(x1,x2,y1,y2,epsfun,nl)])],
    lam, pol, theta, phi, side, ptype, notes).  Same conversion as StructureRCWA.rcwa_model."""
    notes = []
    p = s.get("pattern") or {}
    ptype = str(p.get("type", "none"))
    Lx, Ly = period_of(p)
    dim = pattern_dim(ptype)
    if dim == 0:
        dim = 1; Lx = max(Lx, 1e-3)
    if dim == 1:
        Ly = 1.0
    sup = material_eps(s.get("superstrate", "air"), s)
    sub = material_eps(s.get("substrate", "SiO2"), s)
    src = s.get("source") or {}
    lam = float(src.get("lambda_um", 1.55))
    layers = []
    done = False
    for L in s.get("layers", []):
        t = float(L.get("thickness_um", 0.1))
        if t <= 0:
            continue
        mat = L.get("material", "LiNbO3"); fe = material_eps(mat, s)
        nl = bool(L.get("nonlinear", is_ln(mat))) and is_ln(mat)
        if not done and L.get("patterned") and ptype in ("grating", "dimer_grating", "pillar_array", "nanodisk_array", "metalens"):
            done = True
            e = min(max(float(p.get("etch_um", t) if p.get("etch_um") is not None else t), 0.0), t)
            rects = feature_rects(p, Lx, Ly)
            if e > 1e-9:
                layers.append(dict(d=e, bg=sup, nl=False, rects=[r + (fe, nl) for r in rects], mat=mat))
            if t - e > 1e-9:
                layers.append(dict(d=t - e, bg=fe, nl=nl, rects=[], mat=mat))
        else:
            layers.append(dict(d=t, bg=fe, nl=nl, rects=[], mat=mat))
    if s.get("sheets"):
        notes.append("2D sheets are ignored by this solver")
    th = math.radians(float(src.get("theta_deg", 0) or 0)); ph = math.radians(float(src.get("phi_deg", 0) or 0))
    return dict(Lx=Lx, Ly=Ly, dim=dim, sup=sup, sub=sub, layers=layers, lam=lam, pol=str(src.get("pol", "y")),
                theta=th, phi=ph, side="bottom" if src.get("side") == "bottom" else "top", ptype=ptype, notes=notes,
                patterned=any(L["rects"] for L in layers))


def eps_grid(L, lam, Lx, Ly, nx, ny, comp):
    """Pixel-centre grid (nx, ny) of eps component comp (0,1,2) of layer dict L (list of lists)."""
    bg = L["bg"](lam)[comp]
    g = [[bg] * ny for _ in range(nx)]
    for (x1, x2, y1, y2, f, _) in L["rects"]:
        v = f(lam)[comp]
        for i in range(nx):
            x = (i + 0.5) * Lx / nx
            if not (x1 <= x < x2):
                continue
            for j in range(ny):
                y = (j + 0.5) * Ly / ny
                if y1 <= y < y2:
                    g[i][j] = v
    return g


def lambda_grid(job, lam0, patterned):
    span = 0.01 if patterned else 0.10
    a = param(job, "lambda_min", lam0 - span); b = param(job, "lambda_max", lam0 + span)
    n = max(param(job, "points", 41), 1)
    return [a + (b - a) * k / max(n - 1, 1) for k in range(n)]


def fwhm_interp(x, r):
    i = max(range(len(r)), key=lambda k: r[k]); h = r[i] / 2
    lo = i
    while lo > 0 and r[lo] >= h:
        lo -= 1
    hi = i
    while hi < len(r) - 1 and r[hi] >= h:
        hi += 1
    if r[lo] >= h or r[hi] >= h:
        return float("nan")
    xl = x[lo] + (h - r[lo]) / (r[lo + 1] - r[lo]) * (x[lo + 1] - x[lo])
    xr = x[hi - 1] + (r[hi - 1] - h) / (r[hi - 1] - r[hi]) * (x[hi] - x[hi - 1])
    return xr - xl
