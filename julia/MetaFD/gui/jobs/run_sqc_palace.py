"""Runner for solver `sqc_palace`: AWS Palace ELECTROSTATIC Maxwell capacitance matrix of a floating double-pad transmon
(two pads + coupler bar inside a pocket of a ground plane), or of a straight CPW for validation.

    python3 gui/jobs/run_sqc_palace.py job.json result.json        (on spark; Palace runs on the x86 node 10.0.0.102)

Geometry (params, lengths in um; metal = zero-thickness PEC sheets on the substrate surface z = 0):
    geometry = "transmon":  pads Lp (x) x Wp (y) facing across the junction gap s (x), pocket gap gp to the ground plane,
                            coupler bar wc (x) x lc (y) a distance sc beyond pad 2 (wc = 0: no coupler).
    geometry = "cpw":       straight CPW (centre w_cpw, gaps s_cpw) of lengths L1 and L2 along y; C' = (C(L2) - C(L1)) /
                            (L2 - L1) removes the end fringing; compared with the conformal-mapping C' of the page.
    substrate eps_r, thickness hs below z = 0; vacuum ha above; chip margin `margin` around the pocket. Every outer face of
    the box is grounded (a closed sample box: floor under the substrate, lid above the vacuum), as are the ground planes.
Palace: Problem Electrostatic, terminals = pad1, pad2, coupler (internal 2D boundaries), Ground = ground plane + box.
Output: out/terminal-C.csv (Maxwell matrix, F). Metrics: C_ij in fF, and for the transmon the floating-qubit CΣ (with
CJ = param CJ_fF) and the coupling ratio β computed exactly as src/sqc.jl floating_transmon.
Mesh: gmsh (OpenCASCADE .geo, msh 2.2) on spark, size field refined to h_min at every metal edge inside the pocket.
Palace 0.14 PALACE.sif via apptainer on 10.0.0.102, MPI ranks `np`, under ANALYSIS_3DIC/scripts/guarded.sh + timeout.
params: geometry, Lp, Wp, s, gp, wc, lc, sc, w_cpw, s_cpw, L1, L2, eps_r, hs, ha, margin, h_min, h_max, grade, order, np, CJ_fF,
        wait_min, palace_timeout_s
"""
import os, sys, shlex, subprocess, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
from solver_common import *  # noqa: E402,F401,F403

HOST = os.environ.get("PALACE_HOST", "10.0.0.102")
SIF = os.environ.get("PALACE_SIF", "/scratch1/skoranne/OSS_EDA_TOOLS/PALACE_SIF/PALACE.sif")
AP = os.environ.get("PALACE_APPTAINER", "/scratch1/skoranne/OSS_EDA_TOOLS/APPTAINER_INSTALL/bin/apptainer")
GUARD = os.environ.get("PALACE_GUARD", "/scratch1/skoranne/ANALYSIS_3DIC/scripts/guarded.sh")
GMSH = os.environ.get("PALACE_GMSH", "gmsh")
RBASE = os.environ.get("PALACE_RUNS", "/scratch1/skoranne/metafd_gui_palace")
E = 1e-3     # bounding-box tolerance (um)


def sh(cmd, timeout=None, check=True):
    p = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=timeout)
    if check and p.returncode != 0:
        raise RuntimeError("command failed (%d): %s\n%s\n%s" % (p.returncode, cmd, p.stdout[-3000:], p.stderr[-3000:]))
    return p.stdout


def bbox(x0, y0, x1, y1, z0=-E, z1=E):
    return "%.6f, %.6f, %.6f, %.6f, %.6f, %.6f" % (x0 - E, y0 - E, z0, x1 + E, y1 + E, z1)


def geo_text(rects, pocket, X, Y, hs, ha, hmin, hmax, grade=0.3):
    """rects: [(name, x0, y0, x1, y1)] terminal sheets; pocket: (x0, y0, x1, y1) hole in the ground plane, or None for a
    CPW (then rects[0] is the centre strip and the slot is `pocket`)."""
    g = ['SetFactory("OpenCASCADE");', "Mesh.MshFileVersion = 2.2;", "Mesh.ElementOrder = 1;",
         "Mesh.CharacteristicLengthMax = %.6g;" % hmax, "Mesh.CharacteristicLengthMin = %.6g;" % hmin,
         "Mesh.CharacteristicLengthFromPoints = 0;", "Mesh.CharacteristicLengthExtendFromBoundary = 0;",
         "Box(1) = {%.6f, %.6f, %.6f, %.6f, %.6f, %.6f};" % (-X, -Y, -hs, 2 * X, 2 * Y, hs),
         "Box(2) = {%.6f, %.6f, 0, %.6f, %.6f, %.6f};" % (-X, -Y, 2 * X, 2 * Y, ha),
         "Rectangle(100) = {%.6f, %.6f, 0, %.6f, %.6f};" % (-X, -Y, 2 * X, 2 * Y),
         "Rectangle(101) = {%.6f, %.6f, 0, %.6f, %.6f};" % (pocket[0], pocket[1], pocket[2] - pocket[0], pocket[3] - pocket[1]),
         "gnd() = BooleanDifference{ Surface{100}; Delete; }{ Surface{101}; Delete; };"]
    ids = []
    for i, (_, x0, y0, x1, y1) in enumerate(rects):
        g.append("Rectangle(%d) = {%.6f, %.6f, 0, %.6f, %.6f};" % (110 + i, x0, y0, x1 - x0, y1 - y0))
        ids.append(str(110 + i))
    g.append("BooleanFragments{ Volume{1, 2}; Delete; }{ Surface{gnd(), %s}; Delete; }" % ", ".join(ids))
    g.append("Physical Volume(1) = {Volume In BoundingBox{%s}};" % bbox(-X, -Y, X, Y, -E, ha + E))          # vacuum
    g.append("Physical Volume(2) = {Volume In BoundingBox{%s}};" % bbox(-X, -Y, X, Y, -hs - E, E))          # substrate
    for i, (_, x0, y0, x1, y1) in enumerate(rects):
        g.append("Physical Surface(%d) = {Surface In BoundingBox{%s}};" % (11 + i, bbox(x0, y0, x1, y1)))
    g.append("gp() = Surface In BoundingBox{%s};" % bbox(-X, -Y, X, Y))
    g.append("gp() -= Surface In BoundingBox{%s};" % bbox(*pocket))
    faces = [bbox(-X, -Y, X, Y, -hs - E, -hs + E), bbox(-X, -Y, X, Y, ha - E, ha + E),
             "%.6f, %.6f, %.6f, %.6f, %.6f, %.6f" % (-X - E, -Y - E, -hs - E, -X + E, Y + E, ha + E),
             "%.6f, %.6f, %.6f, %.6f, %.6f, %.6f" % (X - E, -Y - E, -hs - E, X + E, Y + E, ha + E),
             "%.6f, %.6f, %.6f, %.6f, %.6f, %.6f" % (-X - E, -Y - E, -hs - E, X + E, -Y + E, ha + E),
             "%.6f, %.6f, %.6f, %.6f, %.6f, %.6f" % (-X - E, Y - E, -hs - E, X + E, Y + E, ha + E)]
    for f in faces:
        g.append("gp() += Surface In BoundingBox{%s};" % f)
    g.append("Physical Surface(10) = {gp()};")
    # refinement at every metal edge inside (and on) the pocket
    g.append("ec() = Curve In BoundingBox{%s};" % bbox(*pocket))
    # sample every edge at <= h_min/2 (the Distance field is evaluated on `Sampling` points per curve), so long edges are
    # resolved as finely as short ones; size grows linearly away from the edges at rate `grade` up to h_max
    longest = max(pocket[2] - pocket[0], pocket[3] - pocket[1])
    g.append("Field[1] = Distance; Field[1].CurvesList = {ec()}; Field[1].Sampling = %d;" % max(100, int(2 * longest / hmin) + 1))
    g.append("Field[2] = Threshold; Field[2].InField = 1; Field[2].SizeMin = %.6g; Field[2].SizeMax = %.6g;" % (hmin, hmax))
    g.append("Field[2].DistMin = %.6g; Field[2].DistMax = %.6g;" % (hmin, hmin + (hmax - hmin) / grade))
    g.append("Background Field = 2;")
    return "\n".join(g) + "\n"


def run_palace(job, here, tag, geo, nterm, eps_r, R):
    """Mesh `geo` on this host, run Palace electrostatics on HOST, return the Maxwell matrix (F) as a list of rows."""
    rdir = "%s/%s/%s" % (RBASE, job.get("id", "dev"), tag)
    gfile = os.path.join(here, tag + ".geo"); mfile = os.path.join(here, tag + ".msh")
    with open(gfile, "w") as f:
        f.write(geo)
    out = sh("cd %s && %s -3 %s -o %s -format msh22 > %s.gmsh.log 2>&1; grep -E '^Error|nodes .* elements' %s.gmsh.log | tail -3" %
             (shlex.quote(here), GMSH, tag + ".geo", tag + ".msh", tag, tag), timeout=1200, check=False)
    progress("gmsh %s: %s" % (tag, " | ".join(out.strip().splitlines()[-3:])))
    if "Error" in out or not os.path.isfile(mfile) or os.path.getsize(mfile) < 1000:
        raise RuntimeError("gmsh failed for %s:\n%s" % (tag, open(os.path.join(here, tag + ".gmsh.log")).read()[-2500:]))
    cfg = {"Problem": {"Type": "Electrostatic", "Verbose": 2, "Output": rdir + "/out"},
           "Model": {"Mesh": rdir + "/" + tag + ".msh", "L0": 1e-6},
           "Domains": {"Materials": [{"Attributes": [1], "Permittivity": 1.0}, {"Attributes": [2], "Permittivity": eps_r}]},
           "Boundaries": {"Ground": {"Attributes": [10]},
                          "Terminal": [{"Index": i + 1, "Attributes": [11 + i]} for i in range(nterm)]},
           "Solver": {"Order": param(job, "order", 2), "Device": "CPU", "Electrostatic": {"Save": 0},
                      "Linear": {"Type": "BoomerAMG", "KSPType": "CG", "Tol": 1e-10, "MaxIts": 500}}}
    cfile = os.path.join(here, tag + ".json")
    with open(cfile, "w") as f:
        json.dump(cfg, f, indent=1)
    ssh = "ssh -o BatchMode=yes -o ConnectTimeout=10 %s " % HOST
    sh(ssh + shlex.quote("mkdir -p %s && test -f %s && test -x %s" % (rdir, SIF, AP)), timeout=60)
    sh("scp -q %s %s %s:%s/" % (mfile, cfile, HOST, rdir), timeout=600)
    T = int(param(job, "palace_timeout_s", 1800))
    wait_min = int(param(job, "wait_min", 20))
    nproc = param(job, "np", 16)
    cmd = "cd %s && timeout %d %s 12 nice -n 10 %s exec --bind %s %s palace -np %d %s.json > palace.log 2>&1; echo rc=$?; tail -30 palace.log" % (
        rdir, T, GUARD, AP, rdir, SIF, nproc, tag)
    t_wait = time.time()
    while True:      # the node's guarded.sh refuses to start below 60 GB MemAvailable: wait, as run_palace.py does
        av = int(sh(ssh + shlex.quote("awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo"), timeout=60).strip() or 0)
        waited = (time.time() - t_wait) / 60
        if av >= 61:
            progress("running Palace %s (np %d, timeout %d s, %s MemAvailable %d GB) ..." % (tag, nproc, T, HOST, av))
            out = sh(ssh + shlex.quote(cmd), timeout=T + 120)
            if "GUARDED:" not in out or "not starting" not in out:
                break
            progress("guarded.sh refused to start (memory dropped below 60 GB); waiting")
        if waited >= wait_min:
            raise RuntimeError("%s MemAvailable %d GB < 60 GB for %d min: guarded.sh refuses to start Palace" % (HOST, av, wait_min))
        progress("waiting: %s MemAvailable %d GB < 61 GB, %.0f/%d min" % (HOST, av, waited, wait_min))
        time.sleep(60)
    print(out, flush=True)
    csv = sh(ssh + shlex.quote("cat %s/out/terminal-C.csv" % rdir), timeout=60, check=False)
    if "C[i][1]" not in csv:
        raise RuntimeError("Palace produced no terminal-C.csv for %s; log tail:\n%s" % (tag, out[-3000:]))
    rows = [[float(c) for c in ln.split(",")[1:]] for ln in csv.strip().splitlines()[1:]]
    info = sh(ssh + shlex.quote("grep -m3 -iE 'elements|degrees of freedom|ND DOFs|H1 DOFs' %s/palace.log" % rdir), timeout=60, check=False)
    R.setdefault("palace_mesh", {})[tag] = " ".join(info.split())[:300]
    return rows


def floating(Cm, CJ):
    """CΣ and β of the floating double-pad qubit (pads 1, 2; coupler 3 AC-grounded), as src/sqc.jl floating_transmon."""
    M = [row[:] for row in Cm]
    M[0][0] += CJ; M[1][1] += CJ; M[0][1] -= CJ; M[1][0] -= CJ
    C12 = -M[0][1]
    Ca = M[0][0] + M[0][1]; Cb = M[1][1] + M[1][0]
    CS = C12 + Ca * Cb / (Ca + Cb)
    beta = 0.0
    if len(M) >= 3:
        a, b, c, d = M[0][0], M[0][1], M[1][0], M[1][1]
        r1, r2 = -M[0][2], -M[1][2]
        det = a * d - b * c
        V1 = (r1 * d - b * r2) / det; V2 = (a * r2 - c * r1) / det
        beta = V1 - V2
    return CS, beta, C12, Ca, Cb


def body(job, R):
    geom = param(job, "geometry", "transmon")
    eps_r = param(job, "eps_r", 11.45)
    hs = param(job, "hs", 500.0); ha = param(job, "ha", 1000.0); margin = param(job, "margin", 400.0)
    hmin = param(job, "h_min", 4.0); hmax = param(job, "h_max", 150.0)
    grade = param(job, "grade", 0.3)
    here = os.path.dirname(os.path.abspath(sys.argv[2]))
    met = R["metrics"]
    if geom == "transmon":
        Lp = param(job, "Lp", 100.0); Wp = param(job, "Wp", 400.0); s = param(job, "s", 30.0); gp = param(job, "gp", 30.0)
        wc = param(job, "wc", 30.0); lc = param(job, "lc", 200.0); sc = param(job, "sc", 20.0)
        CJ = param(job, "CJ_fF", 0.0) * 1e-15
        for k, v in (("Lp", Lp), ("Wp", Wp), ("s", s), ("gp", gp), ("hs", hs), ("ha", ha), ("h_min", hmin)):
            if not v > 0:
                raise ValueError("%s must be > 0" % k)
        x1 = -s / 2 - Lp; x2 = s / 2 + Lp
        rects = [("pad1", x1, -Wp / 2, -s / 2, Wp / 2), ("pad2", s / 2, -Wp / 2, x2, Wp / 2)]
        xr = x2
        if wc > 0 and lc > 0:
            rects.append(("coupler", x2 + sc, -lc / 2, x2 + sc + wc, lc / 2)); xr = x2 + sc + wc
        pocket = (x1 - gp, -Wp / 2 - gp, xr + gp, Wp / 2 + gp)
        X = max(abs(pocket[0]), abs(pocket[2])) + margin; Y = pocket[3] + margin
        progress("transmon: pads %g x %g um, gap %g, pocket gap %g, coupler %s; box %g x %g x (%g + %g) um, h_min %g" %
                 (Lp, Wp, s, gp, "%gx%g at %g" % (wc, lc, sc) if len(rects) > 2 else "none", 2 * X, 2 * Y, hs, ha, hmin))
        Cm = run_palace(job, here, "transmon", geo_text(rects, pocket, X, Y, hs, ha, hmin, hmax, grade), len(rects), eps_r, R)
        names = [r[0] for r in rects]
        R["maxwell_fF"] = {"names": names, "C": [[c * 1e15 for c in row] for row in Cm]}
        for i in range(len(names)):
            for j in range(len(names)):
                met["C%d%d_fF" % (i + 1, j + 1)] = Cm[i][j] * 1e15
        CS, beta, C12, Ca, Cb = floating(Cm, CJ)
        met["C_sigma_fF"] = CS * 1e15; met["beta"] = beta; met["C12_mutual_fF"] = C12 * 1e15 - CJ * 1e15
        met["Ca_fF"] = Ca * 1e15; met["Cb_fF"] = Cb * 1e15; met["CJ_fF"] = CJ * 1e15
        met["EC_GHz"] = (1.602176634e-19 ** 2 / (2 * CS)) / 6.62607015e-34 / 1e9
        note(R, "Palace electrostatic Maxwell matrix over %s (ground = ground plane + closed box). CΣ = CJ + C12 + CaCb/(Ca+Cb) "
                "with the coupler AC-grounded; β = (V1 − V2)/V_coupler with both pads floating." % ", ".join(names))
    elif geom == "cpw":
        w = param(job, "w_cpw", 10.0); sg = param(job, "s_cpw", 6.0)
        L1 = param(job, "L1", 400.0); L2 = param(job, "L2", 800.0)
        if not (w > 0 and sg > 0 and L2 > L1 > 0):
            raise ValueError("cpw: need w_cpw, s_cpw > 0 and L2 > L1 > 0")
        Cs = []
        for tag, L in (("cpw1", L1), ("cpw2", L2)):
            rects = [("centre", -w / 2, -L / 2, w / 2, L / 2)]
            pocket = (-w / 2 - sg, -L / 2 - sg, w / 2 + sg, L / 2 + sg)
            X = w / 2 + sg + margin; Y = L / 2 + sg + margin
            Cs.append(run_palace(job, here, tag, geo_text(rects, pocket, X, Y, hs, ha, hmin, hmax, grade), 1, eps_r, R)[0][0])
        Cl = (Cs[1] - Cs[0]) / ((L2 - L1) * 1e-6)
        met["C_L1_fF"] = Cs[0] * 1e15; met["C_L2_fF"] = Cs[1] * 1e15; met["Cl_pF_per_m"] = Cl * 1e12
        note(R, "CPW: C' = (C(L2) − C(L1))/(L2 − L1) cancels the end fringing of the slot (closed pocket at both ends).")
    else:
        raise ValueError("geometry must be transmon or cpw")
    note(R, "Palace FEM order %d, h_min %.3g um at the metal edges, h_max %.3g um; zero-thickness PEC sheets; eps_r = %g "
            "(substrate %g um thick on a grounded floor), vacuum %g um to a grounded lid." % (param(job, "order", 2), hmin, hmax, eps_r, hs, ha))


run_job(body)
