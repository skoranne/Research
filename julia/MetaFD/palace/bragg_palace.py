"""Independent AWS Palace (frequency-domain FEM, driven solver) reference for the Kronos gallery Bragg mirror
(src/gallery.jl, scripts/85_kronos_gallery.jl; the MEEP counterpart is meep/bragg_meep.py).

Problem: normal incidence, air | (n 2.32 / n 1.38) x 5, quarter-wave at 550 nm, high index first | glass 1.5
(semi-infinite), lossless, constant indices.  R and T at lambda = 0.40:0.005:0.75 um (71 points) against the exact
characteristic-matrix spectrum.  Output CSV: lambda,R,T,R_exact,T_exact.

Model (same approach as gui/jobs/run_palace.py, but standalone: no GUI job system).  A plane wave at normal incidence
on a laterally uniform stack is the TEM mode of a parallel-plate cell: a column [0,W] x [0,b] x [zb,zt] with PMC walls
on x = const (tangential H = 0), PEC walls on y = const (E = Ey is normal to them) and a lumped port filling each end
face, Direction +Y, with R = eta0/n * b/W, i.e. a sheet impedance eta0/n: the exact absorbing condition for the normally
incident plane wave in a medium of index n.  The bottom port sits in the glass and is matched to n = 1.5, so there is no
back-surface reflection.  W = b = h (one mesh size), 0.4 um of air above and of glass below the coating.
R = |S11|^2.  T = |S21|^2 * R2/R1: this Palace build normalises S21 with the excited port's impedance (found in
run_palace.py on a single film; here checked by R + T = 1, which the script prints).
Mesh: gmsh 4.12 (OpenCASCADE .geo, msh 2.2, straight tetrahedra, uniform size h); Nedelec order = ORDER.
Sweep: 71 explicit frequency points (Samples Type Point, AdaptiveTol 0 = one direct MUMPS solve per frequency).

usage (on spark-bc08, in /scratch1/skoranne/RESEARCH_MM/kronos_yee3d/palace_bragg/):
    python3 bragg_palace.py ORDER H_UM OUT.csv [NP=4] [WAIT_MIN=30]
    e.g.  python3 bragg_palace.py 2 0.0172 bragg_palace_o2_h0172.csv        (h = lambda_min/(10 n_H) = 0.4/23.2)
    BRAGG_DRY=1 ... writes cell.geo / cell.msh / palace.json only (no ssh, no Palace).

Where it runs: this script and gmsh run on spark-bc08 (aarch64).  Palace itself runs on the x86 node 10.0.0.102
(reached by ssh from spark) from the apptainer image /scratch1/skoranne/OSS_EDA_TOOLS/PALACE_SIF/PALACE.sif
(Palace v0.14.0-272-g76aa1a55, MPICH, CPU), with NP MPI ranks, under ANALYSIS_3DIC/scripts/guarded.sh (12 GB cgroup cap;
it refuses to start below 60 GB MemAvailable, so the script waits up to WAIT_MIN minutes for memory) and `timeout`.
Scratch: ./run_<tag>/ on spark, /scratch1/skoranne/metafd_gui_palace/kronos_bragg/<tag>/ on 10.0.0.102.
Needs: python3 + numpy, gmsh with OpenCASCADE, BatchMode ssh to 10.0.0.102.
"""
import json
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
RBASE = os.environ.get("PALACE_RUNS", "/scratch1/skoranne/metafd_gui_palace") + "/kronos_bragg"
ETA0 = 376.730313668
C_UM_GHZ = 299792.458                     # c in um * GHz

lam0, nH, nL, ns, n0, pairs = 0.55, 2.32, 1.38, 1.5, 1.0, 5
dH, dL = lam0 / 4 / nH, lam0 / 4 / nL
total = pairs * (dH + dL)
pad = 0.4
lams = np.round(np.arange(0.40, 0.7501, 0.005), 4)


def exact(lam):
    M = np.eye(2, dtype=complex)
    for _ in range(pairs):
        for n, t in ((nH, dH), (nL, dL)):
            d = 2 * np.pi * n * t / lam
            M = M @ np.array([[np.cos(d), 1j * np.sin(d) / n], [1j * n * np.sin(d), np.cos(d)]])
    B = M[0, 0] + M[0, 1] * ns; C = M[1, 0] + M[1, 1] * ns
    return abs((n0 * B - C) / (n0 * B + C)) ** 2, 4 * n0 * ns / abs(n0 * B + C) ** 2


def sh(cmd, timeout=None, check=True):
    p = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=timeout)
    if check and p.returncode != 0:
        raise RuntimeError("command failed (%d): %s\n%s\n%s" % (p.returncode, cmd, p.stdout[-3000:], p.stderr[-3000:]))
    return p.stdout


def say(*a):
    print("[%7.1fs]" % (time.time() - T0), *a, flush=True)


if len(sys.argv) < 4:
    raise SystemExit("usage: python3 bragg_palace.py ORDER H_UM OUT.csv [NP=4] [WAIT_MIN=30]")
order = int(sys.argv[1]); h = float(sys.argv[2]); out = os.path.abspath(sys.argv[3])
nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 4
wait_min = float(sys.argv[5]) if len(sys.argv) > 5 else 30
if not 1 <= nproc <= 8:
    raise SystemExit("NP must be 1..8 (shared node)")
tag = "o%d_h%04d" % (order, round(h * 1e4))
here = os.path.join(os.path.dirname(out), "run_" + tag)
rdir = "%s/%s" % (RBASE, tag)
os.makedirs(here, exist_ok=True)
T0 = time.time()

# ---------------------------------------------------------------- geometry: column W x b, z down into the glass
W = b = h
zt, zb = pad, -total - pad
slabs = []                                 # (z_lo, z_hi, n), air side first
z = 0.0
for _ in range(pairs):
    for n, t in ((nH, dH), (nL, dL)):
        slabs.append((z - t, z, n)); z -= t
slabs.append((zb, z, ns))
E = 1e-6
g = ['SetFactory("OpenCASCADE");', "Mesh.CharacteristicLengthMax = %.6g;" % h, "Mesh.CharacteristicLengthMin = %.6g;" % (h / 3),
     "Mesh.MshFileVersion = 2.2;", "Mesh.ElementOrder = 1;",
     "Box(1) = {0, 0, %.9g, %.9g, %.9g, %.9g};" % (zb, W, b, zt - zb)]
for i, (z1, z2, _) in enumerate(slabs):
    g.append("Box(%d) = {0, 0, %.9g, %.9g, %.9g, %.9g};" % (i + 2, z1, W, b, z2 - z1))
g.append("BooleanFragments{ Volume{1}; Delete; }{ Volume{2:%d}; Delete; }" % (len(slabs) + 1))
vbb = lambda z1, z2: "Volume In BoundingBox{%.9g, %.9g, %.9g, %.9g, %.9g, %.9g}" % (-E, -E, z1 - E, W + E, b + E, z2 + E)
attr = {n0: 1, nH: 2, nL: 3, ns: 4}        # index -> volume attribute
g.append("Physical Volume(1) = {%s};" % vbb(0.0, zt))
for n in (nH, nL, ns):
    g.append("v%d() = {};" % attr[n])
    for (z1, z2, m) in slabs:
        if m == n:
            g.append("v%d() += %s;" % (attr[n], vbb(z1, z2)))
    g.append("Physical Volume(%d) = {v%d()};" % (attr[n], attr[n]))
sbb = lambda xa, ya, za, xb, yb, zc: "Surface In BoundingBox{%.9g, %.9g, %.9g, %.9g, %.9g, %.9g}" % (xa, ya, za, xb, yb, zc)
g.append("Physical Surface(11) = {%s};" % sbb(-E, -E, zb - E, E, b + E, zt + E))            # PMC x = 0
g.append("Physical Surface(12) = {%s};" % sbb(W - E, -E, zb - E, W + E, b + E, zt + E))     # PMC x = W
g.append("Physical Surface(13) = {%s};" % sbb(-E, -E, zb - E, W + E, E, zt + E))            # PEC y = 0
g.append("Physical Surface(14) = {%s};" % sbb(-E, b - E, zb - E, W + E, b + E, zt + E))     # PEC y = b
g.append("Physical Surface(21) = {%s};" % sbb(-E, -E, zt - E, W + E, b + E, zt + E))        # port 1 (top, air)
g.append("Physical Surface(31) = {%s};" % sbb(-E, -E, zb - E, W + E, b + E, zb + E))        # port 2 (bottom, glass)
with open(os.path.join(here, "cell.geo"), "w") as f:
    f.write("\n".join(g) + "\n")

# ---------------------------------------------------------------- Palace config
R1 = ETA0 / n0 * b / W; R2 = ETA0 / ns * b / W
freqs = [C_UM_GHZ / float(l) for l in lams]
cfg = {"Problem": {"Type": "Driven", "Verbose": 2, "Output": rdir + "/out"},
       "Model": {"Mesh": rdir + "/cell.msh", "L0": 1e-6},
       "Domains": {"Materials": [{"Attributes": [attr[n]], "Permeability": 1.0, "Permittivity": n * n, "LossTan": 0.0}
                                 for n in (n0, nH, nL, ns)]},
       "Boundaries": {"PEC": {"Attributes": [13, 14]}, "PMC": {"Attributes": [11, 12]},
                      "LumpedPort": [{"Index": 1, "R": R1, "Excitation": 1, "Elements": [{"Attributes": [21], "Direction": "+Y"}]},
                                     {"Index": 2, "R": R2, "Elements": [{"Attributes": [31], "Direction": "+Y"}]}]},
       "Solver": {"Order": order, "Device": "CPU",
                  "Driven": {"Samples": [{"Type": "Point", "Freq": freqs}], "AdaptiveTol": 0.0},
                  "Linear": {"Type": "MUMPS", "KSPType": "GMRES", "Tol": 1e-10, "MaxIts": 200, "MGMaxLevels": 1,
                             "ComplexCoarseSolve": True, "PCMatReal": False}}}
with open(os.path.join(here, "palace.json"), "w") as f:
    json.dump(cfg, f, indent=1)
say("bragg/palace %s: column %.4f x %.4f x %.4f um, %d slabs, h = %.4f um (lambda_min/(n_H h) = %.1f), order %d, %d frequencies"
    % (tag, W, b, zt - zb, len(slabs), h, lams[0] / nH / h, order, len(freqs)))

# ---------------------------------------------------------------- mesh (spark)
o = sh("cd %s && %s -3 cell.geo -o cell.msh -format msh22 > gmsh.log 2>&1; grep -E '^Error|nodes .* elements' gmsh.log | tail -4"
       % (shlex.quote(here), GMSH), timeout=1800, check=False)
say("gmsh: " + " | ".join(o.strip().splitlines()[-4:]))
if "Error" in o or not os.path.isfile(os.path.join(here, "cell.msh")) or " 0 nodes" in o:
    raise SystemExit("gmsh failed (needs OpenCASCADE):\n" + open(os.path.join(here, "gmsh.log")).read()[-2000:])
if os.environ.get("BRAGG_DRY"):
    raise SystemExit(0)

# ---------------------------------------------------------------- run Palace on the x86 node (guarded, timeout)
ssh = "ssh -o BatchMode=yes -o ConnectTimeout=10 %s " % HOST
sh(ssh + shlex.quote("mkdir -p %s && test -f %s && test -x %s && test -x %s" % (rdir, SIF, AP, GUARD)), timeout=120)
sh("scp -q %s %s %s:%s/" % (os.path.join(here, "cell.msh"), os.path.join(here, "palace.json"), HOST, rdir), timeout=600)
TMO = int(os.environ.get("PALACE_TIMEOUT_S", "1800"))
cmd = ("cd %s && rm -rf out && timeout %d %s 12 nice -n 10 %s exec --bind %s %s palace -np %d palace.json > palace.log 2>&1; "
       "echo rc=$?; tail -25 palace.log" % (rdir, TMO, GUARD, AP, rdir, SIF, nproc))
t_wait = time.time()
while True:
    av = int(sh(ssh + shlex.quote("awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo"), timeout=120).strip() or 0)
    waited = (time.time() - t_wait) / 60
    if av >= 61:                         # 1 GB margin over guarded.sh's 60 GB gate
        say("running Palace (np %d, timeout %d s, %s MemAvailable %d GB) ..." % (nproc, TMO, HOST, av))
        t_run = time.time()
        o = sh(ssh + shlex.quote(cmd), timeout=TMO + 120)
        wall = time.time() - t_run
        if "GUARDED:" not in o or "not starting" not in o:
            break
        say("guarded.sh refused to start (memory dropped below 60 GB); waiting")
    if waited >= wait_min:
        raise SystemExit("NOT RUN: %s MemAvailable %d GB < 60 GB for %.0f min; guarded.sh (the node's policy) refuses to start Palace"
                         % (HOST, av, waited))
    say("waiting: %s MemAvailable %d GB < 61 GB (guarded.sh starts at 60 GB), %.0f/%.0f min" % (HOST, av, waited, wait_min))
    time.sleep(60)
print(o, flush=True)
sh("scp -q %s:%s/palace.log %s:%s/out/port-S.csv %s/" % (HOST, rdir, HOST, rdir, shlex.quote(here)), timeout=300, check=False)
sh("scp -q %s:%s/out/port-V.csv %s:%s/out/port-I.csv %s/" % (HOST, rdir, HOST, rdir, shlex.quote(here)), timeout=300, check=False)
pS = os.path.join(here, "port-S.csv")
if not os.path.isfile(pS) or "S[1][1]" not in open(pS).read():
    raise SystemExit("Palace produced no port-S.csv; log tail:\n" + o[-3000:])

# ---------------------------------------------------------------- S-parameters -> R, T
txt = open(pS).read().strip().splitlines()
hdr = [c.strip() for c in txt[0].split(",")]
rows = np.array([[float(c) for c in ln.split(",")] for ln in txt[1:]])
i11 = hdr.index("|S[1][1]| (dB)"); i21 = hdr.index("|S[2][1]| (dB)")
lam_p = C_UM_GHZ / rows[:, 0]
k = np.argsort(lam_p)
lam_p = lam_p[k]; R = 10 ** (rows[k, i11] / 10); T = 10 ** (rows[k, i21] / 10) * R2 / R1
if len(lam_p) != len(lams) or abs(lam_p - lams).max() > 1e-6:
    raise SystemExit("Palace returned %d frequencies, not the %d requested wavelengths" % (len(lam_p), len(lams)))
ex = np.array([exact(l) for l in lams])
np.savetxt(out, np.column_stack([lams, R, T, ex[:, 0], ex[:, 1]]), delimiter=",", header="lambda,R,T,R_exact,T_exact", comments="")
log = open(os.path.join(here, "palace.log")).read()
unk = re.search(r"ND \(p = \d+\): (\d+)", log)
nel = re.search(r"^\s*elements\s+\d+\s+\d+\s+\d+\s+(\d+)", log, re.M)
hmm = re.search(r"^\s*h\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)", log, re.M)
tot = re.search(r"^Total\s+[0-9.]+\s+([0-9.]+)", log, re.M)
ver = re.search(r"Git changeset ID: (\S+)", log)
i0 = int(np.argmin(abs(lams - lam0)))
print("palace %s  %s  order %d  h %.4f um (Palace h/Lc %s..%s)  tets %s  ND unknowns %s  np %d  R(550) %.5f %%  R/R_exact %.5f  "
      "max|R-R_exact| %.2e  max|T-T_exact| %.2e  max|R+T-1| %.2e  palace total %s s  wall (ssh+apptainer+palace) %.1f s"
      % (tag, ver.group(1) if ver else "?", order, h, hmm.group(1) if hmm else "?", hmm.group(2) if hmm else "?",
         nel.group(1) if nel else "?", unk.group(1) if unk else "?", nproc, 100 * R[i0], R[i0] / ex[i0, 0],
         abs(R - ex[:, 0]).max(), abs(T - ex[:, 1]).max(), abs(R + T - 1).max(), tot.group(1) if tot else "?", wall))
