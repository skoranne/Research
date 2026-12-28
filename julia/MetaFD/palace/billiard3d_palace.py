"""Independent AWS Palace (frequency-domain FEM, driven & eigenmode) verification for the billiard PIC
(src/billiard.jl, src/billiard_wave.jl, src/billiard_pic.jl, src/billiard_pic3d.jl).

Three subcommands (run on spark-bc08; gmsh meshes on spark, Palace runs on x86 node 10.0.0.102 under guarded.sh):
  1. wall_temp   METAL LAM T_BARRIER BARRIER_MAT TEMP OUT.json [ORDER=2] [NP=4]
     1D/3D TEM parallel-plate stack: SiN(T) -> [optional dielectric/lossy barrier] -> metal surface impedance
     (Rs = eta0/n, Ls = eta0/(omega*k), exact parallel admittance Ys = (n - i*k)/eta0 in Palace's exp(+i*w*t) convention).
     Cross-checks temperature-dependent metal & barrier reflectance R(T) against MetaFD TMM/3D-FDTD and MEEP.

  2. cavity_eigen R_DISC N_MODES H_UM OUT.json [ORDER=2] [NP=4]
     3D tetrahedral Nedelec FEM Eigenmode solve of a thin PEC hexagonal Sinai billiard slab (side a = 1 um,
     disc radius R_DISC, height dz = 0.05 um, PEC on all faces). Below k = pi/dz = 62.8, all eigenmodes are
     pure TMz modes satisfying 2D Dirichlet Helmholtz (nabla^2 + k^2) Ez = 0, cross-checking MetaFD's 4th-order
     cut-cell eigensolver `bw_eigs` on the chaotic r = 0.76 hexagonal Sinai billiard.

  3. guide_temp  POL LAM T_FILM WG TEMP OUT.json [ORDER=2] [NP=4]
     3D SiN strip waveguide (quarter symmetry x>=0, z>=0: PEC/PMC selects unique fundamental TM or TE WavePort
     Mode 1) at temperature TEMP (C), returning n_eff from both the WavePort 2D FEM mode and 3D S21 phase.
     Cross-checks dual-polarization dispersion and dn_eff/dT against MetaFD `bp3_mode` and MEEP `guide_pol`.
"""
import json
import math
import os
import re
import shlex
import subprocess
import sys
import time

import numpy as np

HOST = os.environ.get("PALACE_HOST", "10.0.0.102")
SIF = os.environ.get("PALACE_SIF", "/scratch1/skoranne/OSS_EDA_TOOLS/PALACE_SIF/PALACE.sif")
AP = os.environ.get("PALACE_APPTAINER", "/scratch1/skoranne/OSS_EDA_TOOLS/APPTAINER_INSTALL/bin/apptainer")
GUARD = os.environ.get("PALACE_GUARD", "/scratch1/skoranne/ANALYSIS_3DIC/scripts/guarded.sh")
GMSH = os.environ.get("PALACE_GMSH", "gmsh")
RBASE = os.environ.get("PALACE_RUNS", "/scratch1/skoranne/metafd_gui_palace") + "/billiard_verify"
ETA0 = 376.730313668
C_SI = 299792458.0
C_UM_GHZ = 299792.458
T0 = time.time()


def mat_sin(lam, T=25.0):
    return math.sqrt(1.0 + 3.0249 * lam**2 / (lam**2 - 0.1353406**2) + 40314.0 * lam**2 / (lam**2 - 1239.842**2)) + 2.45e-5 * (T - 25.0)


def mat_ox(lam, T=25.0):
    return (1.452 if lam < 1.1 else 1.444) + 0.95e-5 * (T - 25.0)


METALS_LD = {
    "Al": (14.98, 0.0043, ((0.523, 0.047, 0.0), (0.227, 0.333, 0.162), (0.050, 0.312, 1.544), (0.166, 1.351, 1.808), (0.030, 3.382, 3.473))),
    "Cu": (10.83, 0.0039, ((0.575, 0.030, 0.0), (0.061, 0.378, 0.291), (0.104, 1.056, 2.957), (0.723, 3.213, 5.300), (0.638, 4.305, 11.18))),
    "Ag": (9.01,  0.0038, ((0.845, 0.048, 0.0), (0.065, 3.886, 0.816), (0.124, 0.452, 4.481), (0.011, 0.065, 8.185), (0.840, 0.916, 9.083), (5.646, 2.419, 20.29))),
}
BARRIERS = {
    "Al2O3": lambda lam, T: complex(1.75 + 1.3e-5 * (T - 25.0), 0.0),
    "TaN":   lambda lam, T: complex(2.9, 2.8),
    "TiN":   lambda lam, T: complex(1.8, 3.3),
}


def metal_n(name, lam, T=25.0):
    wp, alpha, osc = METALS_LD[name]
    E = 1.239841984 / lam
    x = max(0.1, 1.0 + alpha * (T - 25.0))
    eps = 1.0 + sum(f * wp**2 / (w0**2 - E**2 - 1j * E * g * (x if k == 0 else 1.0)) for k, (f, g, w0) in enumerate(osc))
    return complex(np.sqrt(eps))


def tmm_normal(n1, layers, nsub, lam):
    k0 = 2.0 * math.pi / lam
    M = np.eye(2, dtype=complex)
    for n, d in layers:
        ph = k0 * n * d
        c, s = np.cos(ph), np.sin(ph)
        M = M @ np.array([[c, -1j * s / n], [-1j * n * s, c]], dtype=complex)
    num = n1 * (M[0, 0] + M[0, 1] * nsub) - (M[1, 0] + M[1, 1] * nsub)
    den = n1 * (M[0, 0] + M[0, 1] * nsub) + (M[1, 0] + M[1, 1] * nsub)
    return float(abs(num / den) ** 2)


def sh(cmd, timeout=None, check=True):
    p = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=timeout)
    if check and p.returncode != 0:
        raise RuntimeError("command failed (%d): %s\n%s\n%s" % (p.returncode, cmd, p.stdout[-2500:], p.stderr[-2500:]))
    return p.stdout


def say(*a):
    print("[%7.1fs]" % (time.time() - T0), *a, flush=True)


def run_gmsh_and_palace(here, tag, geo_lines, cfg, nproc, out_files, wait_min=15):
    os.makedirs(here, exist_ok=True)
    with open(os.path.join(here, "cell.geo"), "w") as f:
        f.write("\n".join(geo_lines) + "\n")
    with open(os.path.join(here, "palace.json"), "w") as f:
        json.dump(cfg, f, indent=1)
    o = sh("cd %s && %s -3 cell.geo -o cell.msh -format msh22 > gmsh.log 2>&1; grep -E '^Error|nodes .* elements' gmsh.log | tail -4"
           % (shlex.quote(here), GMSH), timeout=600, check=False)
    say("gmsh (%s): %s" % (tag, " | ".join(o.strip().splitlines()[-3:])))
    if "Error" in o or not os.path.isfile(os.path.join(here, "cell.msh")):
        raise SystemExit("gmsh failed:\n" + open(os.path.join(here, "gmsh.log")).read()[-2000:])
    if os.environ.get("PALACE_DRY"):
        return 0.0
    rdir = "%s/%s" % (RBASE, tag)
    ssh = "ssh -n -o BatchMode=yes -o ConnectTimeout=10 %s " % HOST
    sh(ssh + shlex.quote("mkdir -p %s && test -f %s && test -x %s && test -x %s" % (rdir, SIF, AP, GUARD)), timeout=120)
    sh("scp -q %s %s %s:%s/" % (os.path.join(here, "cell.msh"), os.path.join(here, "palace.json"), HOST, rdir), timeout=300)
    tmo = int(os.environ.get("PALACE_TIMEOUT_S", "600"))
    cmd = ("cd %s && rm -rf out && timeout %d %s 12 nice -n 10 %s exec --bind %s %s palace -np %d palace.json > palace.log 2>&1; "
           "echo rc=$?; tail -20 palace.log" % (rdir, tmo, GUARD, AP, rdir, SIF, nproc))
    t_wait = time.time()
    while True:
        av = int(sh(ssh + shlex.quote("awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo"), timeout=120).strip() or 0)
        waited = (time.time() - t_wait) / 60.0
        if av >= 61:
            say("running Palace %s (np=%d, MemAvail=%d GB) ..." % (tag, nproc, av))
            t_run = time.time()
            out_txt = sh(ssh + shlex.quote(cmd), timeout=tmo + 120)
            wall = time.time() - t_run
            if "GUARDED:" not in out_txt or "not starting" not in out_txt:
                break
            say("guarded.sh refused to start; waiting")
        if waited >= wait_min:
            raise SystemExit("NOT RUN: %s MemAvailable %d GB < 60 GB" % (HOST, av))
        time.sleep(30)
    sh("scp -q %s:%s/palace.log %s/" % (HOST, rdir, shlex.quote(here)), timeout=120, check=False)
    for fn in out_files:
        sh("scp -q %s:%s/out/%s %s/" % (HOST, rdir, fn, shlex.quote(here)), timeout=120, check=False)
    return wall


def do_wall_temp(argv):
    # wall_temp METAL LAM T_BARRIER BARRIER_MAT TEMP OUT.json [ORDER=2] [NP=4]
    mname = argv[0]; lam = float(argv[1]); d_bar = float(argv[2]); bmat = argv[3]; temp = float(argv[4])
    out_json = os.path.abspath(argv[5])
    order = int(argv[6]) if len(argv) > 6 else 2
    nproc = int(argv[7]) if len(argv) > 7 else 4
    n1 = mat_sin(lam, temp)
    nm = metal_n(mname, lam, temp)
    freq_ghz = C_UM_GHZ / lam
    omega = 2.0 * math.pi * C_SI / (lam * 1e-6)
    Rs = ETA0 / nm.real
    Ls = ETA0 / (omega * nm.imag)
    pad = 0.25
    h = 0.025 if lam < 1.2 else 0.04
    W = b = h
    has_bar = d_bar > 0.0 and bmat.lower() not in ("none", "0", "-")
    zb = -d_bar if has_bar else 0.0
    zt = pad
    E = 1e-6
    g = ['SetFactory("OpenCASCADE");',
         "Mesh.CharacteristicLengthMax = %.6g;" % h,
         "Mesh.CharacteristicLengthMin = %.6g;" % (min(h / 3.0, d_bar) if has_bar else h / 3.0),
         "Mesh.MshFileVersion = 2.2;", "Mesh.ElementOrder = 1;"]
    if has_bar:
        g += ["Box(1) = {0, 0, 0, %.9g, %.9g, %.9g};" % (W, b, zt),
              "Box(2) = {0, 0, %.9g, %.9g, %.9g, %.9g};" % (zb, W, b, d_bar),
              "BooleanFragments{ Volume{1}; Delete; }{ Volume{2}; Delete; }"]
        vbb = lambda z1, z2: "Volume In BoundingBox{%.9g, %.9g, %.9g, %.9g, %.9g, %.9g}" % (-E, -E, z1 - E, W + E, b + E, z2 + E)
        g += ["Physical Volume(1) = {%s};" % vbb(0.0, zt),
              "Physical Volume(2) = {%s};" % vbb(zb, 0.0)]
    else:
        g += ["Box(1) = {0, 0, 0, %.9g, %.9g, %.9g};" % (W, b, zt),
              "Physical Volume(1) = {1};"]
    sbb = lambda xa, ya, za, xb, yb, zc: "Surface In BoundingBox{%.9g, %.9g, %.9g, %.9g, %.9g, %.9g}" % (xa, ya, za, xb, yb, zc)
    g += ["Physical Surface(11) = {%s};" % sbb(-E, -E, zb - E, E, b + E, zt + E),
          "Physical Surface(12) = {%s};" % sbb(W - E, -E, zb - E, W + E, b + E, zt + E),
          "Physical Surface(13) = {%s};" % sbb(-E, -E, zb - E, W + E, E, zt + E),
          "Physical Surface(14) = {%s};" % sbb(-E, b - E, zb - E, W + E, b + E, zt + E),
          "Physical Surface(21) = {%s};" % sbb(-E, -E, zt - E, W + E, b + E, zt + E),
          "Physical Surface(31) = {%s};" % sbb(-E, -E, zb - E, W + E, b + E, zb + E)]
    mats = [{"Attributes": [1], "Permeability": 1.0, "Permittivity": n1 * n1, "LossTan": 0.0}]
    layers_exact = []
    if has_bar:
        nb = BARRIERS[bmat](lam, temp)
        eps_b = nb * nb
        er = float(eps_b.real)
        lt = float(eps_b.imag / er) if abs(eps_b.imag) > 0 else 0.0
        mats.append({"Attributes": [2], "Permeability": 1.0, "Permittivity": er, "LossTan": lt})
        layers_exact.append((nb, d_bar))
    tag = "wall_%s_%s_%dnm_T%d" % (mname, bmat if has_bar else "bare", round(lam * 1000), round(temp))
    here = os.path.join(os.path.dirname(out_json), "run_" + tag)
    rdir = "%s/%s" % (RBASE, tag)
    cfg = {
        "Problem": {"Type": "Driven", "Verbose": 2, "Output": rdir + "/out"},
        "Model": {"Mesh": rdir + "/cell.msh", "L0": 1e-6},
        "Domains": {"Materials": mats},
        "Boundaries": {
            "PEC": {"Attributes": [13, 14]},
            "PMC": {"Attributes": [11, 12]},
            "LumpedPort": [{"Index": 1, "R": ETA0 / n1 * b / W, "Excitation": 1, "Elements": [{"Attributes": [21], "Direction": "+Y"}]}],
            "Impedance": [{"Attributes": [31], "Rs": Rs, "Ls": Ls}],
        },
        "Solver": {
            "Order": order, "Device": "CPU",
            "Driven": {"Samples": [{"Type": "Point", "Freq": [freq_ghz]}], "AdaptiveTol": 0.0},
            "Linear": {"Type": "MUMPS", "KSPType": "GMRES", "Tol": 1e-10, "MaxIts": 200, "MGMaxLevels": 1,
                       "ComplexCoarseSolve": True, "PCMatReal": False},
        },
    }
    wall = run_gmsh_and_palace(here, tag, g, cfg, nproc, ["port-S.csv"])
    pS = os.path.join(here, "port-S.csv")
    txt = open(pS).read().strip().splitlines()
    hdr = [c.strip() for c in txt[0].split(",")]
    row = [float(c) for c in txt[1].split(",")]
    R_palace = 10.0 ** (row[hdr.index("|S[1][1]| (dB)")] / 10.0)
    R_exact = tmm_normal(n1, layers_exact, nm, lam)
    res = {"case": "wall_temp", "metal": mname, "barrier": bmat if has_bar else "none", "d_barrier_um": d_bar,
           "lam_um": lam, "T_C": temp, "n1": n1, "nm_re": nm.real, "nm_im": nm.imag,
           "R_palace": R_palace, "R_exact": R_exact, "abs_err": abs(R_palace - R_exact), "wall_s": wall}
    with open(out_json, "w") as f:
        json.dump(res, f, indent=2)
    print("PALACE wall_temp %s: R_palace=%.6f  R_exact=%.6f  err=%.2e  (%.1fs)" % (tag, R_palace, R_exact, res["abs_err"], wall), flush=True)


def do_cavity_eigen(argv):
    # cavity_eigen R_DISC N_MODES H_UM OUT.json [ORDER=2] [NP=4]
    r_disc = float(argv[0]); n_modes = int(argv[1]); h = float(argv[2]); out_json = os.path.abspath(argv[3])
    order = int(argv[4]) if len(argv) > 4 else 2
    nproc = int(argv[5]) if len(argv) > 5 else 4
    dz = 0.05
    # Unit-side regular hexagon (vertex radius = 1.0, apothem = sqrt(3)/2 = 0.8660254), minus central disc of radius r_disc
    verts = [(math.cos(k * math.pi / 3.0), math.sin(k * math.pi / 3.0)) for k in range(6)]
    g = ['SetFactory("OpenCASCADE");',
         "Mesh.CharacteristicLengthMax = %.6g;" % h,
         "Mesh.CharacteristicLengthMin = %.6g;" % (h / 2.0),
         "Mesh.MshFileVersion = 2.2;", "Mesh.ElementOrder = 1;"]
    for i, (vx, vy) in enumerate(verts):
        g.append("Point(%d) = {%.12g, %.12g, 0};" % (i + 1, vx, vy))
    for i in range(6):
        g.append("Line(%d) = {%d, %d};" % (i + 1, i + 1, (i + 1) % 6 + 1))
    g += ["Curve Loop(1) = {1, 2, 3, 4, 5, 6};",
          "Plane Surface(1) = {1};",
          "Disk(2) = {0, 0, 0, %.12g};" % r_disc,
          "BooleanDifference{ Surface{1}; Delete; }{ Surface{2}; Delete; }",
          "Extrude {0, 0, %.9g} { Surface{1}; }" % dz,
          "Physical Volume(1) = {1};",
          "all_s() = Boundary{ Volume{1}; };",
          "Physical Surface(10) = {all_s()};"]
    # Target frequency slightly below the fundamental Dirichlet mode of the gap (a*sqrt(3)/2 - r_disc)
    gap = math.sqrt(3.0) / 2.0 - r_disc
    k_est = math.pi / max(gap, 0.05) * 0.45
    f_target = k_est * C_UM_GHZ / (2.0 * math.pi)
    tag = "sinai_r%02d_h%03d_o%d" % (round(r_disc * 100), round(h * 1000), order)
    here = os.path.join(os.path.dirname(out_json), "run_" + tag)
    rdir = "%s/%s" % (RBASE, tag)
    cfg = {
        "Problem": {"Type": "Eigenmode", "Verbose": 2, "Output": rdir + "/out"},
        "Model": {"Mesh": rdir + "/cell.msh", "L0": 1e-6},
        "Domains": {"Materials": [{"Attributes": [1], "Permeability": 1.0, "Permittivity": 1.0, "LossTan": 0.0}]},
        "Boundaries": {"PEC": {"Attributes": [10]}},
        "Solver": {
            "Order": order, "Device": "CPU",
            "Eigenmode": {"N": n_modes, "Tol": 1e-8, "Target": f_target, "Save": 0},
            "Linear": {"Type": "MUMPS", "KSPType": "GMRES", "Tol": 1e-10, "MaxIts": 200, "MGMaxLevels": 1},
        },
    }
    wall = run_gmsh_and_palace(here, tag, g, cfg, nproc, ["eig.csv"])
    pE = os.path.join(here, "eig.csv")
    txt = open(pE).read().strip().splitlines()
    freqs = [float(ln.split(",")[1]) for ln in txt[1:]]
    ks = [2.0 * math.pi * f / C_UM_GHZ for f in freqs]
    lam_sq = [k * k for k in ks]
    res = {"case": "cavity_eigen", "r_disc": r_disc, "h_um": h, "order": order,
           "freqs_ghz": freqs, "k": ks, "eig_k2": lam_sq, "wall_s": wall}
    with open(out_json, "w") as f:
        json.dump(res, f, indent=2)
    print("PALACE cavity_eigen r=%.2f: %d modes, lowest k^2 = %s (%.1fs)" %
          (r_disc, len(lam_sq), ", ".join("%.3f" % v for v in lam_sq[:6]), wall), flush=True)


def do_guide_temp(argv):
    # guide_temp POL LAM T_FILM WG TEMP OUT.json [ORDER=2] [NP=4]
    # Full waveguide cross-section (PEC outer box, no PEC slicing the dielectric core) with SLEPc WavePort.
    # For tall waveguides (t_film > wg, both 0.38x0.50 and 0.65x0.80), Mode 1 = TM0 and Mode 2 = TE0.
    pol = argv[0].upper(); lam = float(argv[1]); tf = float(argv[2]); wg = float(argv[3]); temp = float(argv[4])
    out_json = os.path.abspath(argv[5])
    order = int(argv[6]) if len(argv) > 6 else 2
    nproc = int(argv[7]) if len(argv) > 7 else 4
    n1 = mat_sin(lam, temp); n2 = mat_ox(lam, temp)
    freq_ghz = C_UM_GHZ / lam
    Wbox = max(1.4, wg / 2.0 + 1.1); Zbox = max(1.4, tf / 2.0 + 1.1); Ly = 0.5
    h_core = 0.065 if lam < 1.2 else 0.10
    h_clad = 0.22 if lam < 1.2 else 0.30
    E = 1e-6
    sbb = lambda xa, ya, za, xb, yb, zc: "Surface In BoundingBox{%.9g, %.9g, %.9g, %.9g, %.9g, %.9g}" % (xa, ya, za, xb, yb, zc)
    g = ['SetFactory("OpenCASCADE");',
         "Mesh.CharacteristicLengthMax = %.6g;" % h_clad,
         "Mesh.CharacteristicLengthMin = %.6g;" % (h_core / 2.0),
         "Mesh.MshFileVersion = 2.2;", "Mesh.ElementOrder = 1;",
         "Box(1) = {%.9g, 0, %.9g, %.9g, %.9g, %.9g};" % (-Wbox, -Zbox, 2.0 * Wbox, Ly, 2.0 * Zbox),
         "Box(2) = {%.9g, 0, %.9g, %.9g, %.9g, %.9g};" % (-wg / 2.0, -tf / 2.0, wg, Ly, tf),
         "BooleanFragments{ Volume{1}; Delete; }{ Volume{2}; Delete; }",
         "v_core() = Volume In BoundingBox{%.9g, -1e-6, %.9g, %.9g, %.9g, %.9g};" % (-wg / 2.0 - E, -tf / 2.0 - E, wg / 2.0 + E, Ly + E, tf / 2.0 + E),
         "all_v() = Volume{:}; all_v() -= v_core();",
         "Physical Volume(1) = {v_core()}; Physical Volume(2) = {all_v()};",
         "Field[1] = Box; Field[1].VIn = %.6g; Field[1].VOut = %.6g;" % (h_core, h_clad),
         "Field[1].XMin = %.9g; Field[1].XMax = %.9g;" % (-wg / 2.0 - 0.15, wg / 2.0 + 0.15),
         "Field[1].YMin = 0; Field[1].YMax = %.9g;" % Ly,
         "Field[1].ZMin = %.9g; Field[1].ZMax = %.9g; Field[1].Thickness = 0.4; Background Field = 1;" % (-tf / 2.0 - 0.15, tf / 2.0 + 0.15),
         "Physical Surface(11) = {%s};" % sbb(-Wbox - E, -E, -Zbox - E, -Wbox + E, Ly + E, Zbox + E),
         "Physical Surface(12) = {%s};" % sbb(Wbox - E, -E, -Zbox - E, Wbox + E, Ly + E, Zbox + E),
         "Physical Surface(13) = {%s};" % sbb(-Wbox - E, -E, -Zbox - E, Wbox + E, Ly + E, -Zbox + E),
         "Physical Surface(14) = {%s};" % sbb(-Wbox - E, -E, Zbox - E, Wbox + E, Ly + E, Zbox + E),
         "Physical Surface(21) = {%s};" % sbb(-Wbox - E, -E, -Zbox - E, Wbox + E, E, Zbox + E),
         "Physical Surface(22) = {%s};" % sbb(-Wbox - E, Ly - E, -Zbox - E, Wbox + E, Ly + E, Zbox + E)]
    mode_idx = 1 if (pol == "TM" if tf >= wg else pol == "TE") else 2
    tag = "guide_%s_%dnm_T%d" % (pol, round(lam * 1000), round(temp))
    here = os.path.join(os.path.dirname(out_json), "run_" + tag)
    rdir = "%s/%s" % (RBASE, tag)
    cfg = {
        "Problem": {"Type": "Driven", "Verbose": 2, "Output": rdir + "/out"},
        "Model": {"Mesh": rdir + "/cell.msh", "L0": 1e-6},
        "Domains": {"Materials": [
            {"Attributes": [1], "Permeability": 1.0, "Permittivity": n1 * n1, "LossTan": 0.0},
            {"Attributes": [2], "Permeability": 1.0, "Permittivity": n2 * n2, "LossTan": 0.0},
        ]},
        "Boundaries": {
            "PEC": {"Attributes": [11, 12, 13, 14]},
            "WavePort": [
                {"Index": 1, "Attributes": [21], "Excitation": 1, "Mode": mode_idx, "SolverType": "SLEPc"},
                {"Index": 2, "Attributes": [22], "Mode": mode_idx, "SolverType": "SLEPc"},
            ],
        },
        "Solver": {
            "Order": order, "Device": "CPU",
            "Driven": {"Samples": [{"Type": "Point", "Freq": [freq_ghz]}], "AdaptiveTol": 0.0},
            "Linear": {"Type": "MUMPS", "KSPType": "GMRES", "Tol": 1e-10, "MaxIts": 200, "MGMaxLevels": 1,
                       "ComplexCoarseSolve": True, "PCMatReal": False},
        },
    }
    wall = run_gmsh_and_palace(here, tag, g, cfg, nproc, ["port-S.csv"])
    log = open(os.path.join(here, "palace.log")).read()
    m_kn = re.search(r"Port 1, mode \d+: k[^=]+=\s*([+-]?\d+\.\d+(?:[eE][+-]?\d+)?)", log)
    k0_m = 2.0 * math.pi / (lam * 1e-6)
    neff_wp = float(m_kn.group(1)) / k0_m if m_kn else None
    pS = os.path.join(here, "port-S.csv")
    txt = open(pS).read().strip().splitlines()
    hdr = [c.strip() for c in txt[0].split(",")]
    row = [float(c) for c in txt[1].split(",")]
    s21_db = row[hdr.index("|S[2][1]| (dB)")]
    deg_col = [i for i, h in enumerate(hdr) if "arg(S[2][1])" in h][0]
    s21_deg = row[deg_col]
    ph_rad = -math.radians(s21_deg)
    k0_um = 2.0 * math.pi / lam
    target_n = neff_wp if neff_wp else 0.5 * (n1 + n2)
    n_cand = [(ph_rad + 2.0 * math.pi * k) / (k0_um * Ly) for k in range(-5, 6)]
    neff_s21 = min(n_cand, key=lambda v: abs(v - target_n))
    res = {"case": "guide_temp", "pol": pol, "lam_um": lam, "t_um": tf, "w_um": wg, "T_C": temp,
           "n1": n1, "n2": n2, "neff_waveport": neff_wp, "neff_s21": neff_s21, "S21_dB": s21_db, "wall_s": wall}
    with open(out_json, "w") as f:
        json.dump(res, f, indent=2)
    print("PALACE guide_temp %s: neff_s21=%.6f  neff_wp=%s  |S21|=%.4f dB  (%.1fs)" %
          (tag, neff_s21, ("%.6f" % neff_wp) if neff_wp else "N/A", s21_db, wall), flush=True)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    sub = sys.argv[1]
    if sub == "wall_temp":
        do_wall_temp(sys.argv[2:])
    elif sub == "cavity_eigen":
        do_cavity_eigen(sys.argv[2:])
    elif sub == "guide_temp":
        do_guide_temp(sys.argv[2:])
    else:
        raise SystemExit("unknown subcommand: " + sub)
