"""Runner for solver `palace`: AWS Palace (FEM, frequency-domain driven) linear R / T of a 1D grating or a film at normal
incidence, y-polarised.

    python3 gui/jobs/run_palace.py job.json result.json        (on spark; Palace itself runs on the x86 node 10.0.0.102)

Symmetry cell.  For normal incidence with E along y on an x-periodic grating that is mirror-symmetric about x = Λ/4 and
x = 3Λ/4 (true for gratings and dimer gratings: each bar is centred on one of these planes), the field is even about
both planes and invariant along y.  The cell [Λ/4, 3Λ/4] x [0, b] with PMC walls on x = const (tangential H = 0, Ey even)
and PEC walls on y = const (Ey normal to them, allowed) carries exactly the periodic normal-incidence solution: it is a
parallel-plate (TEM) guide whose fundamental mode is the normally incident plane wave.  Ports: lumped ports filling the
top (air) and bottom (substrate) faces, Direction +Y, R = η0/n × b / (Λ/2) = the TEM wave impedance of that face, i.e.
matched (first-order absorbing) for the zeroth order; R = |S11|², T = |S21|² (power waves).  Evanescent orders decay
inside the 1.5 µm padding.  Valid only while only the zeroth order propagates (Λ < λ / n_sub); checked.
Materials are frequency independent in Palace: ε at λ0 (diagonal anisotropic LiNbO3, loss tangent 1/loss_Q).
Mesh: gmsh (OpenCASCADE .geo, msh 2.2) on 10.0.0.102; Palace 0.14 PALACE.sif via apptainer, MPI ranks `np`,
under ANALYSIS_3DIC/scripts/guarded.sh (memory cap) + timeout.  Linear only (no χ2).
params: order, h_um, np, lambda_min, lambda_max, points
"""
import os, sys, math, cmath, subprocess, shlex
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
from solver_common import *  # noqa: E402,F401,F403

HOST = os.environ.get("PALACE_HOST", "10.0.0.102")
SIF = os.environ.get("PALACE_SIF", "/scratch1/skoranne/OSS_EDA_TOOLS/PALACE_SIF/PALACE.sif")
AP = os.environ.get("PALACE_APPTAINER", "/scratch1/skoranne/OSS_EDA_TOOLS/APPTAINER_INSTALL/bin/apptainer")
GUARD = os.environ.get("PALACE_GUARD", "/scratch1/skoranne/ANALYSIS_3DIC/scripts/guarded.sh")
# the mesh is made where the runner runs (spark: /usr/bin/gmsh 4.12 with OpenCASCADE); the gmsh on 10.0.0.102 has no OCC
GMSH = os.environ.get("PALACE_GMSH", "gmsh")
RBASE = os.environ.get("PALACE_RUNS", "/scratch1/skoranne/metafd_gui_palace")
ETA0 = 376.730313668


def sh(cmd, timeout=None, check=True):
    p = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=timeout)
    if check and p.returncode != 0:
        raise RuntimeError("command failed (%d): %s\n%s\n%s" % (p.returncode, cmd, p.stdout[-3000:], p.stderr[-3000:]))
    return p.stdout


def body(job, R):
    s = job["structure"]
    m = model(s)
    R["notes"] += m["notes"]
    if m["ptype"] not in ("none", "grating", "dimer_grating"):
        raise ValueError("palace runner: 1D gratings and films only (symmetry cell), got %s" % m["ptype"])
    if abs(m["theta"]) > 1e-9 or m["side"] != "top" or m["pol"] not in ("y", "p"):
        raise ValueError("palace runner: normal incidence from the superstrate, y-polarised only (PMC/PEC symmetry cell)")
    lam0 = m["lam"]
    Lam = m["Lx"] if m["patterned"] else 0.5
    x0, x1 = Lam / 4, 3 * Lam / 4
    W = x1 - x0
    h = param(job, "h_um", 0.04)
    b = h
    order = param(job, "order", 2)
    nproc = param(job, "np", 8)
    lams = lambda_grid(job, lam0, m["patterned"])
    nsub = cmath.sqrt(m["sub"](lam0)[1]).real; nsup = cmath.sqrt(m["sup"](lam0)[1]).real
    if m["patterned"] and Lam >= min(lams) / max(nsub, nsup):
        warn(R, "Λ = %.4f ≥ λ/n: higher diffraction orders propagate, the lumped (zeroth-order) ports are not matched to them" % Lam)
    pad = 1.5
    layers = m["layers"]
    ttot = sum(L["d"] for L in layers)
    zt, zb = pad, -ttot - pad
    Q = s.get("loss_Q")
    tand = 1 / float(Q) if isinstance(Q, (int, float)) and Q > 0 else 0.0
    # --- pieces (box, material key) ---
    pieces = []                       # (x_lo, x_hi, z_lo, z_hi, key)
    mats = {}                         # key -> (eps tuple at λ0, lossy)

    def key_of(f, name):
        e = f(lam0)
        k = "m%d" % len(mats) if name not in mats else name
        if name not in mats:
            mats[name] = (e, name)
        return name
    z = 0.0
    for L in layers:
        ztop, zbot = -z, -z - L["d"]
        if L["rects"]:
            for (a1, a2, _, _, fe, _) in L["rects"]:
                lo, hi = max(a1, x0), min(a2, x1)
                if hi - lo > 1e-9:
                    pieces.append((lo, hi, zbot, ztop, key_of(fe, "L%d_%s" % (len(pieces), "ln"))))
            if L["bg"] is not m["sup"]:
                raise ValueError("palace runner: the etched regions of the patterned layer must be the superstrate material")
        else:
            pieces.append((x0, x1, zbot, ztop, key_of(L["bg"], "layer%d" % len(pieces))))
        z += L["d"]
    pieces.append((x0, x1, zb, -ttot, key_of(m["sub"], "substrate")))
    mats["air"] = (m["sup"](lam0), "sup")
    # --- geo ---
    E = 1e-6
    g = ['SetFactory("OpenCASCADE");', "Mesh.CharacteristicLengthMax = %.6g;" % h, "Mesh.CharacteristicLengthMin = %.6g;" % (h / 3),
         "Mesh.MshFileVersion = 2.2;", "Mesh.ElementOrder = 1;",
         "Box(1) = {%.9g, 0, %.9g, %.9g, %.9g, %.9g};" % (x0, zb, W, b, zt - zb)]
    for i, (a1, a2, z1, z2, _) in enumerate(pieces):
        g.append("Box(%d) = {%.9g, 0, %.9g, %.9g, %.9g, %.9g};" % (i + 2, a1, z1, a2 - a1, b, z2 - z1))
    g.append("BooleanFragments{ Volume{1}; Delete; }{ Volume{2:%d}; Delete; }" % (len(pieces) + 1))
    groups = {}
    for i, (a1, a2, z1, z2, k) in enumerate(pieces):
        groups.setdefault(k, []).append("Volume In BoundingBox{%.9g, %.9g, %.9g, %.9g, %.9g, %.9g}" % (a1 - E, -E, z1 - E, a2 + E, b + E, z2 + E))
    g.append("allv() = Volume{:};")
    g.append("nonair() = {};")
    attr = {}
    for n, (k, lst) in enumerate(groups.items()):
        g.append("v%d() = {};" % n)
        for q in lst:
            g.append("v%d() += %s;" % (n, q))
        g.append("Physical Volume(%d) = {v%d()};" % (n + 2, n))
        g.append("nonair() += v%d();" % n)
        attr[k] = n + 2
    g.append("airv() = allv();")
    g.append("airv() -= nonair();")
    g.append("Physical Volume(1) = {airv()};")
    sbb = lambda xa, ya, za, xb, yb, zb_: "Surface In BoundingBox{%.9g, %.9g, %.9g, %.9g, %.9g, %.9g}" % (xa, ya, za, xb, yb, zb_)
    g.append("Physical Surface(11) = {%s};" % sbb(x0 - E, -E, zb - E, x0 + E, b + E, zt + E))          # PMC x = x0
    g.append("Physical Surface(12) = {%s};" % sbb(x1 - E, -E, zb - E, x1 + E, b + E, zt + E))          # PMC x = x1
    g.append("Physical Surface(13) = {%s};" % sbb(x0 - E, -E, zb - E, x1 + E, E, zt + E))              # PEC y = 0
    g.append("Physical Surface(14) = {%s};" % sbb(x0 - E, b - E, zb - E, x1 + E, b + E, zt + E))      # PEC y = b
    g.append("Physical Surface(21) = {%s};" % sbb(x0 - E, -E, zt - E, x1 + E, b + E, zt + E))         # port 1 (top, air)
    g.append("Physical Surface(31) = {%s};" % sbb(x0 - E, -E, zb - E, x1 + E, b + E, zb + E))         # port 2 (substrate)
    geo = "\n".join(g) + "\n"
    # --- palace config ---
    domains = [{"Attributes": [1], "Permeability": 1.0, "Permittivity": mats["air"][0][1].real, "LossTan": 0.0}]
    for k, a in attr.items():
        e = mats[k][0]
        lossy = any(abs(c.imag) > 0 for c in e)
        domains.append({"Attributes": [a], "Permeability": 1.0, "Permittivity": [e[0].real, e[1].real, e[2].real],
                        "MaterialAxes": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                        "LossTan": (e[1].imag / e[1].real) if lossy else 0.0})
    R1 = ETA0 / nsup * b / W; R2 = ETA0 / nsub * b / W
    rdir = "%s/%s" % (RBASE, job.get("id", "dev"))
    cfg = {"Problem": {"Type": "Driven", "Verbose": 2, "Output": rdir + "/out"},
           "Model": {"Mesh": rdir + "/cell.msh", "L0": 1e-6},
           "Domains": {"Materials": domains},
           "Boundaries": {"PEC": {"Attributes": [13, 14]}, "PMC": {"Attributes": [11, 12]},
                          "LumpedPort": [{"Index": 1, "R": R1, "Excitation": 1, "Elements": [{"Attributes": [21], "Direction": "+Y"}]},
                                         {"Index": 2, "R": R2, "Elements": [{"Attributes": [31], "Direction": "+Y"}]}]},
           "Solver": {"Order": order, "Device": "CPU",
                      "Driven": {"Samples": [{"Type": "Point", "Freq": [299792.458 / l for l in lams]}], "AdaptiveTol": 0.0},
                      "Linear": {"Type": "MUMPS", "KSPType": "GMRES", "Tol": 1e-10, "MaxIts": 200, "MGMaxLevels": 1,
                                 "ComplexCoarseSolve": True, "PCMatReal": False}}}
    here = os.path.dirname(os.path.abspath(sys.argv[2]))
    with open(os.path.join(here, "cell.geo"), "w") as f:
        f.write(geo)
    with open(os.path.join(here, "palace.json"), "w") as f:
        json.dump(cfg, f, indent=1)
    progress("palace: half cell %.4f x %.4f x %.3f um, h = %.3f, order %d, %d frequencies, %d domains; staging on %s" %
             (W, b, zt - zb, h, order, len(lams), len(domains), HOST))
    ssh = "ssh -o BatchMode=yes -o ConnectTimeout=10 %s " % HOST
    sh(ssh + shlex.quote("mkdir -p %s && test -f %s && test -x %s" % (rdir, SIF, AP)), timeout=60)
    out = sh("cd %s && %s -3 cell.geo -o cell.msh -format msh22 > gmsh.log 2>&1; grep -E '^Error|nodes .* elements' gmsh.log | tail -4" % (shlex.quote(here), GMSH), timeout=600, check=False)
    progress("gmsh: " + " | ".join(out.strip().splitlines()[-4:]))
    if "Error" in out or not os.path.isfile(os.path.join(here, "cell.msh")) or " 0 nodes" in out:
        raise RuntimeError("gmsh failed (needs OpenCASCADE):\n" + open(os.path.join(here, "gmsh.log")).read()[-2000:])
    sh("scp -q %s %s %s:%s/" % (os.path.join(here, "cell.msh"), os.path.join(here, "palace.json"), HOST, rdir), timeout=300)
    T = int(param(job, "palace_timeout_s", 1800))
    # the node's policy (ANALYSIS_3DIC/scripts/queue_*.sh): every solver run goes through guarded.sh, which refuses to start
    # below 60 GB MemAvailable; like those queues we wait (not skip) while memory is short, up to wait_min minutes
    wait_min = int(param(job, "wait_min", 20))
    cmd = "cd %s && timeout %d %s 12 nice -n 10 %s exec --bind %s %s palace -np %d palace.json > palace.log 2>&1; echo rc=$?; tail -25 palace.log" % (
        rdir, T, GUARD, AP, rdir, SIF, nproc)
    t_wait = time.time()
    while True:
        av = int(sh(ssh + shlex.quote("awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo"), timeout=60).strip() or 0)
        waited = (time.time() - t_wait) / 60
        if av >= 61:          # 1 GB margin over guarded.sh's 60 GB gate (memory moves between our check and its check)
            progress("running Palace (np %d, timeout %d s, %s MemAvailable %d GB) ..." % (nproc, T, HOST, av))
            out = sh(ssh + shlex.quote(cmd), timeout=T + 120)
            if "GUARDED:" not in out or "not starting" not in out:
                break
            progress("guarded.sh refused to start (memory dropped below 60 GB); waiting")
        if waited >= wait_min:
            raise RuntimeError("%s MemAvailable %d GB < 60 GB for %d min: the node's guarded.sh policy refuses to start Palace; "
                               "try again later or raise wait_min" % (HOST, av, wait_min))
        progress("waiting: %s MemAvailable %d GB < 61 GB (guarded.sh starts at 60 GB), %.0f/%d min" % (HOST, av, waited, wait_min))
        time.sleep(60)
    print(out, flush=True)
    csv = sh(ssh + shlex.quote("cat %s/out/port-S.csv" % rdir), timeout=60, check=False)
    if "S[1][1]" not in csv:
        raise RuntimeError("Palace produced no port-S.csv; log tail:\n" + out[-3000:])
    rows = [ln.split(",") for ln in csv.strip().splitlines()[1:]]
    hdr = [c.strip() for c in csv.strip().splitlines()[0].split(",")]
    i11 = hdr.index("|S[1][1]| (dB)"); i21 = hdr.index("|S[2][1]| (dB)")
    fghz = [float(r[0]) for r in rows]
    Rs = [10 ** (float(r[i11]) / 10) for r in rows]; Ts = [10 ** (float(r[i21]) / 10) * R2 / R1 for r in rows]
    # Palace normalises S21 with the excited port's impedance: so the power transmission is |S21|^2 R2/R1; measured
    # |S21|^2 = 1.2852 for the 0.3 um film vs T_tmm = 0.8900 = 1.2852 / (R1/R2 = n_sub/n_sup = 1.444), hence the factor R2/R1
    lam_out = [299792.458 / f for f in fghz]
    order_idx = sorted(range(len(lam_out)), key=lambda k: lam_out[k])
    lam_out = [lam_out[k] for k in order_idx]; Rs = [Rs[k] for k in order_idx]; Ts = [Ts[k] for k in order_idx]
    R["spectra"] = {"x": lam_out, "xlabel": "λ (µm)", "series": {"R": Rs, "T": Ts, "A": [1 - a - c for a, c in zip(Rs, Ts)]}}
    k0 = min(range(len(lam_out)), key=lambda k: abs(lam_out[k] - lam0))
    met = R["metrics"]
    met["R"] = Rs[k0]; met["T"] = Ts[k0]; met["A"] = 1 - Rs[k0] - Ts[k0]
    if m["patterned"] and len(Rs) > 4:
        base = (Rs[0] + Rs[-1]) / 2
        i = max(range(len(Rs)), key=lambda k: abs(Rs[k] - base))
        if 0 < i < len(Rs) - 1:
            met["lambda_res_um"] = lam_out[i]
    nel = sh(ssh + shlex.quote("grep -m1 -A3 'elements' %s/palace.log | head -4" % rdir), timeout=60, check=False)
    R["palace_log_tail"] = out[-4000:]
    note(R, "Palace FEM (order %d, h = %.3f um) on the PMC/PEC symmetry cell [Λ/4, 3Λ/4] x b; lumped ports matched to the "
            "zeroth-order TEM wave (R1 = %.3f, R2 = %.3f ohm); ε frequency independent at λ0 = %.4f um" % (order, h, R1, R2, lam0))
    note(R, "Palace has no χ2: linear R/T only. " + " ".join(nel.split()[:12]))


run_job(body)
