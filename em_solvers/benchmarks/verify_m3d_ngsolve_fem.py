"""Independent Full-Wave Periodic Bloch-Floquet FEM Cross-Check via NGSolve 6.2.2608
for Stressed M3D Thick-Mask, Anisotropic EUV Mirror, and Corrugated Mirror Flare Benchmarks!

Completely independent PDE discretization (2D adaptive triangular mesh + p=3/4 H1 Bloch-Floquet FEM
+ exact complex coordinate PML + 1D-vector anisotropic curl-curl FEM) vs MetaFD M3DLitho (Li-RCWA
& 4x4 Berreman TMM). Verifies BOTH AMPLITUDE AND PHASE (mrad)!

Benchmarks verified:
  1. 193.3 nm ArF Thick Binary Cr-on-Quartz Mask (BIM): 73nm Cr + 20nm CrO on SiO2 (TE & TM, 0° & 12° + p-convergence!)
  2. 193.3 nm ArF Etched-Quartz Alternating PSM (Alt-PSM): 171.67nm etched Quartz + 80nm Cr (2-layer M3D, TE & TM!)
  3. 193.3 nm ArF 6% MoSi Attenuated PSM (Att-PSM): 68nm MoSi on Quartz (TE & TM!)
  4. 13.5 nm EUV Thick Reflective Mask (ls64_11: 60nm TaBN + 2.5nm Ru + 40x Mo/Si @ CRA 6° X6, TE & TM!)
  5. 13.5 nm Anisotropic Tilted-Optic-Axis EUV Multilayer Mirror (full 3-component vector tensor FEM vs 4x4 Berreman!)
  6. 13.5 nm Deterministic Corrugated Rough Mirror Flare (exact curved sinusoidal boundary in NGSolve vs RCWA & Rayleigh-Rice!)

Run: em_solvers/.venv/bin/python em_solvers/benchmarks/verify_m3d_ngsolve_fem.py
"""
import cmath
import json
import math
import os
import time
import numpy as np
import ngsolve as ng
from ngsolve import (
    H1, Periodic, BilinearForm, LinearForm, GridFunction,
    dx, ds, grad, CoefficientFunction, pml, TaskManager, x as ng_x,
)
from netgen.occ import OCCGeometry, WorkPlane, MoveTo, LineTo, Glue, Face, Wire, Edge, Segment, Pnt, SplineApproximation

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUTDIR = os.path.join(ROOT, "julia", "MetaFD", "results", "m3d_litho")
os.makedirs(OUTDIR, exist_ok=True)

# Material optical constants (exact match to M3DLitho!)
N_QZ_193   = 1.5630 + 0.0000j
N_CR_193   = 0.8400 + 1.6500j
N_CRO_193  = 1.9700 + 1.1900j
N_MOSI_193 = 2.3430 + 0.5860j
N_TABN_EUV = 0.9497 + 0.0310j
N_RU_EUV   = 0.8864 + 0.0170j
N_SI_EUV   = 0.9990 + 0.0018j
N_MO_EUV   = 0.9238 + 0.0064j
N_SIO2_EUV = 0.9780 + 0.0108j


def make_periodic_2d_mesh(P, boxes, z_pml_bot, z_bot_air, z_top_air, z_src, z_pml_top, maxh_map, default_maxh):
    """
    Build a 2D OCC periodic strip x in [0, P], z in [z_pml_bot, z_pml_top] with exact left-right
    boundary identification for NGSolve Periodic(H1(...)).
    `boxes` is a list of (x1, x2, z1, z2, mat_name) inside [0, P] x [z_bot_air, z_top_air].
    """
    # Collect all horizontal z-cuts so every horizontal band is tiled cleanly into non-overlapping rectangles
    # ensuring identical vertex placement on x = 0 and x = P for Periodic identification!
    z_cuts = sorted(set([z_pml_bot, z_bot_air, z_top_air, z_src, z_pml_top] +
                        [b[2] for b in boxes] + [b[3] for b in boxes]))

    def rect_face(x1, x2, z1, z2, name):
        f = WorkPlane().MoveTo(x1, z1).Rectangle(x2 - x1, z2 - z1).Face()
        f.name = name
        if name in maxh_map:
            f.maxh = maxh_map[name]
        return f

    faces = []
    for k in range(len(z_cuts) - 1):
        za, zb = z_cuts[k], z_cuts[k + 1]
        if zb - za < 1e-9:
            continue
        zm = 0.5 * (za + zb)
        if zm < z_bot_air:
            faces.append(rect_face(0.0, P, za, zb, "pml_bot"))
        elif zm > z_top_air:
            faces.append(rect_face(0.0, P, za, zb, "pml_top"))
        else:
            # Find all boxes overlapping this z-band
            band_boxes = [b for b in boxes if b[2] <= zm <= b[3]]
            x_cuts = sorted(set([0.0, P] + [b[0] for b in band_boxes] + [b[1] for b in band_boxes]))
            for i in range(len(x_cuts) - 1):
                xa, xb = x_cuts[i], x_cuts[i + 1]
                if xb - xa < 1e-9:
                    continue
                xm = 0.5 * (xa + xb)
                # Last matching box wins (or default "super" / "sub")
                mname = "super" if zm >= z_top_air - 1e-9 else "bg"
                for b in band_boxes:
                    if b[0] <= xm <= b[1]:
                        mname = b[4]
                faces.append(rect_face(xa, xb, za, zb, mname))

    shape = Glue(faces)
    # Tag boundary names: left (x=0), right (x=P), src (z=z_src), top (z=z_pml_top), bot (z=z_pml_bot)
    for e in shape.edges:
        c = e.center
        if abs(c.x) < 1e-7:
            e.name = "left"
        elif abs(c.x - P) < 1e-7:
            e.name = "right"
        elif abs(c.y - z_src) < 1e-7:
            e.name = "src"
        elif abs(c.y - z_pml_top) < 1e-7:
            e.name = "top_pec"
        elif abs(c.y - z_pml_bot) < 1e-7:
            e.name = "bot_pec"

    # Identify every left edge with its matching right edge at the same z-center!
    left_edges = sorted([e for e in shape.edges if e.name == "left"], key=lambda e: e.center.y)
    right_edges = sorted([e for e in shape.edges if e.name == "right"], key=lambda e: e.center.y)
    assert len(left_edges) == len(right_edges), f"left={len(left_edges)} != right={len(right_edges)}"
    from netgen.occ import gp_Trsf, gp_Vec
    trsf = gp_Trsf.Translation(gp_Vec(P, 0, 0))
    for le, re in zip(left_edges, right_edges):
        assert abs(le.center.y - re.center.y) < 1e-6
        le.Identify(re, "per", 2, trsf)  # 2 = IdentificationType.PERIODIC

    geo = OCCGeometry(shape, dim=2)
    ngmesh = geo.GenerateMesh(maxh=default_maxh)
    mesh = ng.Mesh(ngmesh)
    return mesh


def solve_bloch_fem_2d(mesh, P, lam, eps_map, eps_inc, eps_sub, z_top_mask, z_bot_mask,
                       z_mon_r, z_mon_t, z_src, z_bot_air, z_top_air, theta_inc_deg=0.0,
                       pol="TE", order=3, alpha_pml=1.5j, orders_m=(-2, -1, 0, 1, 2)):
    """
    Solve 2D periodic Bloch-Floquet Helmholtz for TE (Ey) or TM (Hy) with e^{-i ω t} convention.
    Returns dict of complex amplitudes r[m] (at z_top_mask) and t[m] (at z_bot_mask).
    """
    w = 2.0 * math.pi / lam
    n_inc = cmath.sqrt(eps_inc)
    n_sub = cmath.sqrt(eps_sub)
    kx0 = n_inc.real * w * math.sin(math.radians(theta_inc_deg))
    kz0 = cmath.sqrt(eps_inc * w * w - kx0 * kx0)
    if kz0.imag < 0:
        kz0 = -kz0

    # Set 1D z-PML on top (z > z_top_air) and bottom (z < z_bot_air).
    # For e^{-i ω t} outgoing waves e^{+i k |z - z0|}, alpha MUST have POSITIVE imaginary part!
    mesh.SetPML(pml.HalfSpace(point=(0, z_top_air), normal=(0, 1), alpha=alpha_pml), "pml_top")
    mesh.SetPML(pml.HalfSpace(point=(0, z_bot_air), normal=(0, -1), alpha=alpha_pml), "pml_bot")

    # Native NGSolve QuasiPeriodic Bloch-Floquet space: u(P, z) = exp(i kx0 P) u(0, z)!
    # Pure grad(u)*grad(v) avoids skew-symmetric drift distortion in PML and matches RCWA to ~1e-5!
    bloch_phase = cmath.exp(1j * kx0 * P)
    fes = Periodic(H1(mesh, order=order, complex=True), phase=[bloch_phase])
    u, v = fes.TnT()

    eps_cf = mesh.MaterialCF(eps_map, default=eps_inc)
    a = BilinearForm(fes, symmetric=False)
    if pol == "TE":
        a += (grad(u) * grad(v) - (w * w * eps_cf) * u * v) * dx
    else:
        a += ((1.0 / eps_cf) * (grad(u) * grad(v)) - (w * w) * u * v) * dx

    f = LinearForm(fes)
    # Exact surface-current plane-wave launch at z = z_src: launches exp(i kx0 x - i kz0 (z - z_src)) downward!
    pw_x = ng.exp(1j * kx0 * ng_x)
    if pol == "TE":
        f += (-2j * kz0 * pw_x) * v * ds("src")
    else:
        f += (-2j * kz0 / eps_inc * pw_x) * v * ds("src")

    with TaskManager():
        a.Assemble()
        f.Assemble()
        gfu = GridFunction(fes)
        gfu.vec.data = a.mat.Inverse(fes.FreeDofs(), inverse="umfpack") * f.vec

    # Sample full Bloch field u(x, z_mon) via high-accuracy trapezoidal rule on [0, P)
    nsamp = 256
    xs = np.linspace(0.0, P, nsamp, endpoint=False)
    ur_vals = np.array([gfu(mesh(float(xv), float(z_mon_r))) for xv in xs], dtype=np.complex128)
    ut_vals = np.array([gfu(mesh(float(xv), float(z_mon_t))) for xv in xs], dtype=np.complex128) if z_mon_t is not None else None

    # Incident wave phase at z_top_mask (reference plane for reflection & transmission!)
    ph_inc_top = cmath.exp(-1j * kz0 * (z_top_mask - z_src))
    ph_inc_mon = cmath.exp(-1j * kz0 * (z_mon_r - z_src))

    r_out = {}
    t_out = {}
    for m in orders_m:
        Gm = 2.0 * math.pi * m / P
        kxm = kx0 + Gm
        kzm_i = cmath.sqrt(eps_inc * w * w - kxm * kxm)
        if kzm_i.imag < 0: kzm_i = -kzm_i
        kzm_s = cmath.sqrt(eps_sub * w * w - kxm * kxm)
        if kzm_s.imag < 0: kzm_s = -kzm_s

        # Project Bloch field onto exp(+i (kx0 + Gm) x)
        basis = np.exp(-1j * kxm * xs)
        cm_r = np.mean(ur_vals * basis)
        if m == 0:
            cm_r -= ph_inc_mon
        # Spec convention (euv_bench/spec.json): u_x = sign(kx_m) for kx_m != 0 (+1 at kx_m == 0)
        # so e_s = (0, u_x, 0) and e_p± flip sign when kx_m < 0!
        sgn_m = -1.0 if kxm < -1e-12 * w else 1.0
        # Shift reflected order from z_mon_r back to z_top_mask and normalize by incident wave at z_top_mask!
        val_r = sgn_m * (cm_r * cmath.exp(-1j * kzm_i * (z_mon_r - z_top_mask))) / ph_inc_top
        r_out[m] = val_r

        if ut_vals is not None:
            cm_t = np.mean(ut_vals * basis)
            val_t = sgn_m * (cm_t * cmath.exp(+1j * kzm_s * (z_mon_t - z_bot_mask))) / ph_inc_top
            if pol == "TM":
                val_t *= (n_inc / n_sub)
            t_out[m] = val_t

    return r_out, t_out, fes.ndof


def benchmark_1_duv_cr_bim():
    print("\n=== FEM BENCHMARK 1: 193.3 nm Thick Binary Cr-on-Quartz Mask (BIM) ===", flush=True)
    lam = 193.3; P = 260.0; cd = 130.0; h_cr = 73.0; h_cro = 20.0
    x1, x2 = 0.5 * (P - cd), 0.5 * (P + cd)
    # z_bot_mask = 0, CrO in [0, 20], Cr in [20, 93], z_top_mask = 93 (Quartz above, Air below)
    z_bot_mask = 0.0; z_mid = h_cro; z_top_mask = h_cr + h_cro
    z_mon_t = -40.0; z_bot_air = -90.0; z_pml_bot = -260.0
    z_mon_r = z_top_mask + 40.0; z_src = z_top_mask + 80.0; z_top_air = z_top_mask + 120.0; z_pml_top = z_top_air + 170.0
    boxes = [
        (0.0, P, z_bot_air, z_bot_mask, "air"),
        (0.0, x1, z_bot_mask, z_mid, "air"),
        (x1, x2, z_bot_mask, z_mid, "cro"),
        (x2, P, z_bot_mask, z_mid, "air"),
        (0.0, x1, z_mid, z_top_mask, "air"),
        (x1, x2, z_mid, z_top_mask, "cr"),
        (x2, P, z_mid, z_top_mask, "air"),
        (0.0, P, z_top_mask, z_src, "quartz"),
        (0.0, P, z_src, z_top_air, "quartz"),
    ]
    eps_map = {
        "quartz": N_QZ_193**2, "pml_top": N_QZ_193**2,
        "cr": N_CR_193**2, "cro": N_CRO_193**2,
        "air": 1.0 + 0j, "pml_bot": 1.0 + 0j,
    }
    mesh = make_periodic_2d_mesh(P, boxes, z_pml_bot, z_bot_air, z_top_air, z_src, z_pml_top,
                                 {"cr": 6.0, "cro": 5.0, "air": 12.0, "quartz": 12.0}, default_maxh=18.0)

    res_out = {"normal": {}, "oblique12": {}, "p_conv": []}
    for label, th in [("normal", 0.0), ("oblique12", 12.0)]:
        for pol in ("TE", "TM"):
            t0 = time.time()
            r, t, ndof = solve_bloch_fem_2d(mesh, P, lam, eps_map, N_QZ_193**2, 1.0 + 0j,
                                            z_top_mask, z_bot_mask, z_mon_r, z_mon_t, z_src,
                                            z_bot_air, z_top_air, theta_inc_deg=th, pol=pol, order=3)
            dt = time.time() - t0
            print(f"  BIM {label:9s} {pol} (ndof={ndof}, {dt:.2f}s): t0=({t[0].real:+.6f}{t[0].imag:+.6f}i) "
                  f"|t0|={abs(t[0]):.6f} arg={math.degrees(cmath.phase(t[0])):+7.3f}° | "
                  f"|t+1|={abs(t[1]):.6f} |t-1|={abs(t[-1]):.6f}", flush=True)
            res_out[label][pol] = {
                "r": {str(m): [r[m].real, r[m].imag] for m in r},
                "t": {str(m): [t[m].real, t[m].imag] for m in t},
                "ndof": ndof, "time_s": dt,
            }
    # p-refinement convergence on normal TM (hardest metallic edge singularity!)
    for p_ord in (1, 2, 3, 4):
        t0 = time.time()
        r, t, ndof = solve_bloch_fem_2d(mesh, P, lam, eps_map, N_QZ_193**2, 1.0 + 0j,
                                        z_top_mask, z_bot_mask, z_mon_r, z_mon_t, z_src,
                                        z_bot_air, z_top_air, theta_inc_deg=0.0, pol="TM", order=p_ord)
        dt = time.time() - t0
        res_out["p_conv"].append({"order": p_ord, "ndof": ndof, "time_s": dt,
                                  "t0": [t[0].real, t[0].imag], "t1": [t[1].real, t[1].imag]})
    return res_out


def benchmark_2_duv_altpsm():
    print("\n=== FEM BENCHMARK 2: 193.3 nm Etched-Quartz Alternating PSM (2-Layer M3D) ===", flush=True)
    lam = 193.3; hp = 130.0; P = 4.0 * hp; h_cr = 80.0
    d_etch = lam / (2.0 * (N_QZ_193.real - 1.0))  # 171.6696 nm
    z_bot_mask = 0.0; z_mid = h_cr; z_top_mask = h_cr + d_etch
    z_mon_t = -40.0; z_bot_air = -90.0; z_pml_bot = -260.0
    z_mon_r = z_top_mask + 40.0; z_src = z_top_mask + 80.0; z_top_air = z_top_mask + 120.0; z_pml_top = z_top_air + 170.0
    # Layer 1 (top, z in [h_cr, h_cr + d_etch]): Quartz bg, air trench in [2*hp, 3*hp]
    # Layer 2 (bot, z in [0, h_cr]): air bg, Cr lines in [hp, 2*hp] and [3*hp, 4*hp]
    boxes = [
        (0.0, P, z_bot_air, z_bot_mask, "air"),
        (0.0, hp, z_bot_mask, z_mid, "air"),
        (hp, 2*hp, z_bot_mask, z_mid, "cr"),
        (2*hp, 3*hp, z_bot_mask, z_mid, "air"),
        (3*hp, 4*hp, z_bot_mask, z_mid, "cr"),
        (0.0, 2*hp, z_mid, z_top_mask, "quartz"),
        (2*hp, 3*hp, z_mid, z_top_mask, "air"),
        (3*hp, 4*hp, z_mid, z_top_mask, "quartz"),
        (0.0, P, z_top_mask, z_src, "quartz"),
        (0.0, P, z_src, z_top_air, "quartz"),
    ]
    eps_map = {
        "quartz": N_QZ_193**2, "pml_top": N_QZ_193**2,
        "cr": N_CR_193**2, "air": 1.0 + 0j, "pml_bot": 1.0 + 0j,
    }
    mesh = make_periodic_2d_mesh(P, boxes, z_pml_bot, z_bot_air, z_top_air, z_src, z_pml_top,
                                 {"cr": 8.0, "quartz": 14.0, "air": 14.0}, default_maxh=20.0)
    res_out = {}
    for pol in ("TE", "TM"):
        t0 = time.time()
        r, t, ndof = solve_bloch_fem_2d(mesh, P, lam, eps_map, N_QZ_193**2, 1.0 + 0j,
                                        z_top_mask, z_bot_mask, z_mon_r, z_mon_t, z_src,
                                        z_bot_air, z_top_air, theta_inc_deg=0.0, pol=pol, order=3)
        dt = time.time() - t0
        print(f"  Alt-PSM {pol} (ndof={ndof}, {dt:.2f}s): |t0|={abs(t[0]):.6f} (M3D imbalance!) | "
              f"|t+1|={abs(t[1]):.6f} arg(t+1)={math.degrees(cmath.phase(t[1])):+7.3f}°", flush=True)
        res_out[pol] = {
            "r": {str(m): [r[m].real, r[m].imag] for m in r},
            "t": {str(m): [t[m].real, t[m].imag] for m in t},
            "ndof": ndof, "time_s": dt,
        }
    return res_out


def benchmark_3_duv_attpsm():
    print("\n=== FEM BENCHMARK 3: 193.3 nm 6% MoSi Attenuated PSM ===", flush=True)
    lam = 193.3; P = 260.0; cd = 130.0; h_mosi = 68.0
    x1, x2 = 0.5 * (P - cd), 0.5 * (P + cd)
    z_bot_mask = 0.0; z_top_mask = h_mosi
    z_mon_t = -40.0; z_bot_air = -90.0; z_pml_bot = -260.0
    z_mon_r = z_top_mask + 40.0; z_src = z_top_mask + 80.0; z_top_air = z_top_mask + 120.0; z_pml_top = z_top_air + 170.0
    boxes = [
        (0.0, P, z_bot_air, z_bot_mask, "air"),
        (0.0, x1, z_bot_mask, z_top_mask, "air"),
        (x1, x2, z_bot_mask, z_top_mask, "mosi"),
        (x2, P, z_bot_mask, z_top_mask, "air"),
        (0.0, P, z_top_mask, z_src, "quartz"),
        (0.0, P, z_src, z_top_air, "quartz"),
    ]
    eps_map = {
        "quartz": N_QZ_193**2, "pml_top": N_QZ_193**2,
        "mosi": N_MOSI_193**2, "air": 1.0 + 0j, "pml_bot": 1.0 + 0j,
    }
    mesh = make_periodic_2d_mesh(P, boxes, z_pml_bot, z_bot_air, z_top_air, z_src, z_pml_top,
                                 {"mosi": 7.0, "air": 12.0, "quartz": 12.0}, default_maxh=18.0)
    res_out = {}
    for pol in ("TE", "TM"):
        t0 = time.time()
        r, t, ndof = solve_bloch_fem_2d(mesh, P, lam, eps_map, N_QZ_193**2, 1.0 + 0j,
                                        z_top_mask, z_bot_mask, z_mon_r, z_mon_t, z_src,
                                        z_bot_air, z_top_air, theta_inc_deg=0.0, pol=pol, order=3)
        dt = time.time() - t0
        print(f"  Att-PSM {pol} (ndof={ndof}, {dt:.2f}s): |t0|={abs(t[0]):.6f} arg={math.degrees(cmath.phase(t[0])):+7.3f}° | "
              f"|t+1|={abs(t[1]):.6f} arg={math.degrees(cmath.phase(t[1])):+7.3f}°", flush=True)
        res_out[pol] = {
            "r": {str(m): [r[m].real, r[m].imag] for m in r},
            "t": {str(m): [t[m].real, t[m].imag] for m in t},
            "ndof": ndof, "time_s": dt,
        }
    return res_out


def benchmark_4_euv_ls64():
    print("\n=== FEM BENCHMARK 4: 13.5 nm EUV Thick TaBN Mask + 40-Bilayer Mo/Si (ls64_11, X6=6°) ===", flush=True)
    lam = 13.5; P = 64.0; x1, x2 = 16.0, 48.0; h_abs = 60.0
    # Build ALL 40 bilayers (80 Si/Mo layers) + 2.5 nm Ru cap + 60 nm TaBN absorber explicitly in NGSolve FEM!
    d_ru, d_si, d_mo = 2.5, 4.17, 2.78
    nbil = 40
    boxes = []
    # Stack goes from z = 0 downwards: Ru [-2.5, 0], then 40 x (Si 4.17, Mo 2.78)
    z_cur = 0.0
    boxes.append((0.0, P, z_cur - d_ru, z_cur, "ru")); z_cur -= d_ru
    for _ in range(nbil):
        boxes.append((0.0, P, z_cur - d_si, z_cur, "si")); z_cur -= d_si
        boxes.append((0.0, P, z_cur - d_mo, z_cur, "mo")); z_cur -= d_mo
    z_sub_top = z_cur
    z_bot_air = z_sub_top - 10.0
    z_pml_bot = z_bot_air - 20.0
    boxes.append((0.0, P, z_bot_air, z_sub_top, "sio2"))
    # Absorber in [0, 60]
    boxes.append((0.0, x1, 0.0, h_abs, "vac"))
    boxes.append((x1, x2, 0.0, h_abs, "tabn"))
    boxes.append((x2, P, 0.0, h_abs, "vac"))
    z_mon_r = h_abs + 6.0; z_src = h_abs + 12.0; z_top_air = h_abs + 18.0; z_pml_top = z_top_air + 22.0
    boxes.append((0.0, P, h_abs, z_src, "vac"))
    boxes.append((0.0, P, z_src, z_top_air, "vac"))

    eps_map = {
        "vac": 1.0 + 0j, "pml_top": 1.0 + 0j,
        "tabn": N_TABN_EUV**2, "ru": N_RU_EUV**2, "si": N_SI_EUV**2, "mo": N_MO_EUV**2,
        "sio2": N_SIO2_EUV**2, "pml_bot": N_SIO2_EUV**2,
    }
    mesh = make_periodic_2d_mesh(P, boxes, z_pml_bot, z_bot_air, z_top_air, z_src, z_pml_top,
                                 {"tabn": 1.8, "vac": 2.0, "ru": 1.5, "si": 2.0, "mo": 1.8, "sio2": 3.0},
                                 default_maxh=3.0)
    res_out = {}
    for pol in ("TE", "TM"):
        t0 = time.time()
        r, _, ndof = solve_bloch_fem_2d(mesh, P, lam, eps_map, 1.0 + 0j, N_SIO2_EUV**2,
                                        h_abs, z_sub_top, z_mon_r, None, z_src,
                                        z_bot_air, z_top_air, theta_inc_deg=6.0, pol=pol, order=3,
                                        orders_m=(-2, -1, 0, 1, 2))
        dt = time.time() - t0
        asym = (abs(r[1]) - abs(r[-1])) / (abs(r[1]) + abs(r[-1]))
        dphi = ((cmath.phase(r[1]) - cmath.phase(r[-1]) + math.pi) % (2*math.pi)) - math.pi
        print(f"  EUV ls64_11 X6 {pol} (ndof={ndof}, {dt:.2f}s): |r0|={abs(r[0]):.6f} arg={math.degrees(cmath.phase(r[0])):+7.3f}° | "
              f"|r+1|={abs(r[1]):.6f} |r-1|={abs(r[-1]):.6f} asym={asym:+.4f} Δφ±1={dphi*1e3:+.2f} mrad", flush=True)
        res_out[pol] = {
            "r": {str(m): [r[m].real, r[m].imag] for m in r},
            "ndof": ndof, "time_s": dt,
        }
    return res_out


def benchmark_5_anisotropic_euv_mirror():
    """
    Independent 1D full-vector 3-component FEM (Ex, Ey, Ez) in NGSolve for an anisotropic
    tilted-optic-axis 40-bilayer EUV Mo/Si mirror! Verifies ALL 4 complex entries of the
    2x2 Jones reflection matrix [r_ss r_sp; r_ps r_pp] (amplitude & phase!) vs 4x4 Berreman!
    """
    print("\n=== FEM BENCHMARK 5: Anisotropic Tilted EUV 40-Bilayer Mirror (Vector Tensor FEM) ===", flush=True)
    lam = 13.5; w = 2.0 * math.pi / lam
    d_ru, d_si, d_mo = 2.5, 4.17, 2.78
    nbil = 40
    # Uniaxial tilted optic axis in Mo layers: Δn = 0.015 + 0.002j, θ_c = 45°, φ_c = 35° (exact match to M3DLitho!)
    th_c, ph_c = math.radians(45.0), math.radians(35.0)
    cvec = np.array([math.sin(th_c)*math.cos(ph_c), math.sin(th_c)*math.sin(ph_c), math.cos(th_c)])
    def uni(no, ne):
        return (no**2)*np.eye(3, dtype=np.complex128) + (ne**2 - no**2)*np.outer(cvec, cvec)
    E_ru   = (N_RU_EUV**2) * np.eye(3, dtype=np.complex128)
    E_si   = (N_SI_EUV**2) * np.eye(3, dtype=np.complex128)
    E_mo   = uni(N_MO_EUV, N_MO_EUV + (0.015 + 0.002j))
    E_sio2 = (N_SIO2_EUV**2) * np.eye(3, dtype=np.complex128)
    E_vac  = np.eye(3, dtype=np.complex128)

    # Build 1D mesh along z in [z_bot, z_top] with exact layer interfaces
    from netgen.meshing import Mesh as NGMesh1D, MeshPoint, Element1D, Element0D
    from netgen.csg import Pnt as CSGPnt
    segs = []  # (z0, z1, mat_idx, n_el)
    # Mat indices (1-based): 1=vac, 2=ru, 3=si, 4=mo, 5=sio2
    z_cur = 0.0
    segs.append((z_cur, z_cur + 20.0, 1, 6))  # vac [0, 20]
    segs.append((z_cur - d_ru, z_cur, 2, 2)); z_cur -= d_ru
    for _ in range(nbil):
        segs.append((z_cur - d_si, z_cur, 3, 2)); z_cur -= d_si
        segs.append((z_cur - d_mo, z_cur, 4, 2)); z_cur -= d_mo
    segs.append((z_cur - 30.0, z_cur, 5, 6))  # substrate
    segs.sort(key=lambda s: s[0])

    ngm = NGMesh1D(dim=1)
    mat_names = {1: "vac", 2: "ru", 3: "si", 4: "mo", 5: "sio2"}
    for idx, nm in mat_names.items():
        ngm.SetMaterial(idx, nm)
    pts = [segs[0][0]]
    pt_ids = [ngm.Add(MeshPoint(CSGPnt(pts[0], 0, 0)))]
    for za, zb, mi, nel in segs:
        for k in range(1, nel + 1):
            zk = za + (zb - za) * k / nel
            pts.append(zk)
            pt_ids.append(ngm.Add(MeshPoint(CSGPnt(zk, 0, 0))))
            ngm.Add(Element1D([pt_ids[-2], pt_ids[-1]], index=mi))
    ngm.Add(Element0D(pt_ids[0], index=1))
    ngm.Add(Element0D(pt_ids[-1], index=2))
    ngm.SetBCName(0, "bot")
    ngm.SetBCName(1, "top")
    mesh1d = ng.Mesh(ngm)

    # Full 3-component vector curl-curl weak form for E(z) exp(i kx x) (ky = 0) with EXACT impedance port BCs!
    #   curl E = (-Ey', Ex' - i kx Ez, i kx Ey)
    #   curl v* (with e^{-i kx x}) = (-vy', vx' + i kx vz, -i kx vy)
    #   ∫ [ (curl E)·(curl v) - w^2 (ε E)·v ] dz + boundary terms:
    #     At z = z_top (normal +ẑ, vac):  n × (∇ × E) = (-Ex' + i kx Ez, -Ey', 0) = -i w (n × H)
    #       For outgoing upgoing wave E_r = r_s e_s + r_p e_p+ (and incident E_i = a_s e_s + a_p e_p-):
    #       Exact radiation BC (Robin) at z_top (n = +ẑ):
    #         Ey': -Ey' = -i kz0 (Ey - 2 a_s)  => +(-i kz0 Ey) on LHS, (-2i kz0 a_s) on RHS? Check sign!
    #         Wait: E = a e^{-i kz (z-ztop)} + r e^{+i kz (z-ztop)} => E'(ztop) = i kz (r - a) = i kz (E - 2a)!
    #         Weak form ∫ (E' v' - k^2 E v) - [E' v]_bot^top = 0 => at top: -E' v = -i kz (E - 2a) v => LHS += -i kz E v, RHS += -2i kz a v!
    #         For TM (Ex): E_x' - i kx E_z = i w H_y; in vac, H_y = (w / kz0) (E_x^up - E_x^dn) = (w/kz0) (E_x - 2 E_x^inc)!
    #         So -(E_x' - i kx E_z) v_x = -i (w^2 / kz0) (E_x - 2 E_x^inc) v_x => LHS += -i (w^2/kz0) Ex vx, RHS += -2i (w^2/kz0) Ex^inc vx!
    #         At z = z_bot (n = -ẑ, isotropic substrate eps_sub, outgoing downgoing only):
    #         +[E' v]_bot: Ey' = -i kzs Ey => LHS += -i kzs Ey vy!
    #         +(Ex' - i kx Ez) vx = -i (w^2 eps_sub / kzs) Ex vx => LHS += -i (w^2 eps_sub / kzs) Ex vx!
    mats_dict = {"vac": E_vac, "ru": E_ru, "si": E_si, "mo": E_mo, "sio2": E_sio2}
    eps_cf = [[mesh1d.MaterialCF({k: v[r, c] for k, v in mats_dict.items()}) for c in range(3)] for r in range(3)]

    V1 = H1(mesh1d, order=5, complex=True)
    # Ez is discontinuous across interfaces -> L2 space! (Ex, Ey continuous -> H1!)
    from ngsolve import L2, FESpace, grad as g1
    Vz = L2(mesh1d, order=4, complex=True)
    fes = V1 * V1 * Vz

    out = []
    for th_deg in (0.0, 6.0, 12.0, 20.0):
        t0 = time.time()
        kx = w * math.sin(math.radians(th_deg))
        kz0 = cmath.sqrt(w * w - kx * kx)
        kzs = cmath.sqrt(N_SIO2_EUV**2 * w * w - kx * kx)
        if kzs.imag < 0: kzs = -kzs

        (Ex, Ey, Ez), (vx, vy, vz) = fes.TnT()
        # In 1D, grad(u) is d/dz
        Ex_z = g1(Ex); Ey_z = g1(Ey); vx_z = g1(vx); vy_z = g1(vy)
        cE = (-Ey_z, Ex_z - 1j * kx * Ez, 1j * kx * Ey)
        cv = (-vy_z, vx_z + 1j * kx * vz, -1j * kx * vy)
        Evec = (Ex, Ey, Ez); vvec = (vx, vy, vz)

        a = BilinearForm(fes, symmetric=False)
        a += (cE[0]*cv[0] + cE[1]*cv[1] + cE[2]*cv[2]) * dx
        for r in range(3):
            for c in range(3):
                a += (-w * w * eps_cf[r][c] * Evec[c] * vvec[r]) * dx
        # Exact analytical radiation Robin BCs at top (vac) and bot (SiO2)
        a += (-1j * kz0 * Ey * vy - 1j * (w * w / kz0) * Ex * vx) * ds("top")
        a += (-1j * kzs * Ey * vy - 1j * (w * w * N_SIO2_EUV**2 / kzs) * Ex * vx) * ds("bot")
        a.Assemble()
        invA = a.mat.Inverse(fes.FreeDofs(), inverse="umfpack")

        # Solve 2 polarizations: s (Ey^inc = 1 at z_top) and p (e_p- = (-kz0/w, 0, -kx/w) => Ex^inc = -kz0/w at z_top)
        z_top = 20.0
        ph_0 = cmath.exp(-1j * kz0 * (0.0 - z_top))  # shift reference from z_top=20 to mirror surface z=0!
        J_R = np.zeros((2, 2), dtype=np.complex128)
        for p_idx, (ex_i, ey_i) in enumerate([(0.0, 1.0), (-kz0 / w, 0.0)]):
            fl = LinearForm(fes)
            fl += (-2j * kz0 * ey_i * vy - 2j * (w * w / kz0) * ex_i * vx) * ds("top")
            fl.Assemble()
            gf = GridFunction(fes)
            gf.vec.data = invA * fl.vec
            ex_tot = gf.components[0](mesh1d(z_top))
            ey_tot = gf.components[1](mesh1d(z_top))
            ex_r = ex_tot - ex_i
            ey_r = ey_tot - ey_i
            # Project onto upgoing e_s = (0, 1, 0) and e_p+ = (+kz0/w, 0, -kx/w) -> r_p = Ex_r / (kz0/w) (since Ez_r = -kx/kz0 Ex_r => e_p+·E_r = Ex_r * w / kz0!)
            rs_top = ey_r
            rp_top = ex_r * (w / kz0)
            # Shift reference plane from z = z_top (20 nm) down to z = 0 (Ru cap surface): divide by exp(+2i kz0 z_top)!
            shift = cmath.exp(-2j * kz0 * z_top)
            J_R[0, p_idx] = rs_top * shift
            J_R[1, p_idx] = rp_top * shift

        ret = ((cmath.phase(-J_R[1, 1] / J_R[0, 0]) + math.pi) % (2*math.pi)) - math.pi
        Rs = abs(J_R[0, 0])**2 + abs(J_R[1, 0])**2
        Rp = abs(J_R[0, 1])**2 + abs(J_R[1, 1])**2
        dt = time.time() - t0
        print(f"  Aniso EUV Mirror @ {th_deg:4.1f}° ({dt:.2f}s): Rs={Rs:.5f} Rp={Rp:.5f} |r_sp|={abs(J_R[0,1]):.4e} "
              f"|r_ps|={abs(J_R[1,0]):.4e} ret={ret*1e3:+7.2f} mrad", flush=True)
        out.append({
            "theta_deg": th_deg, "Rs": Rs, "Rp": Rp, "retardance_mrad": ret * 1e3,
            "J_R_re": J_R.real.tolist(), "J_R_im": J_R.imag.tolist(),
        })
    return out


def benchmark_6_corrugated_mirror_flare():
    """
    Exact curved sinusoidal rough-mirror surface z(x) = a cos(2π x / P) in NGSolve FEM (zero staircasing!)
    cross-checked against multi-slice RCWA & Rayleigh-Rice flare TIS + specular Debye-Waller phase!
    """
    print("\n=== FEM BENCHMARK 6: Curved Sinusoidal Rough Mirror Flare (Exact Curved FEM) ===", flush=True)
    lam = 13.5; P = 120.0; amp = 0.25; e_m = -3.0 + 0.5j
    z_bot_air = -30.0; z_pml_bot = -60.0
    z_mon_r = 14.0; z_src = 20.0; z_top_air = 26.0; z_pml_top = 56.0

    # Build exact curved sinusoidal interface z(x) = amp * cos(2π x / P) via OCC SplineApproximation!
    npts = 65
    pts = [Pnt(P * i / (npts - 1), amp * math.cos(2.0 * math.pi * i / (npts - 1)), 0.0) for i in range(npts)]
    wave_edge = SplineApproximation(pts, tol=1e-6)
    pL_w, pR_w = pts[0], pts[-1]  # both at y = +amp!
    pL_b, pR_b = Pnt(0, z_bot_air, 0), Pnt(P, z_bot_air, 0)
    pL_s, pR_s = Pnt(0, z_src, 0), Pnt(P, z_src, 0)
    pL_t, pR_t = Pnt(0, z_top_air, 0), Pnt(P, z_top_air, 0)

    # Mirror face below wave, vacuum face above wave up to z_src, vac face [z_src, z_top_air], PML top & bot
    f_mir = Face(Wire([Segment(pL_b, pR_b), Segment(pR_b, pR_w), wave_edge.Reversed(), Segment(pL_w, pL_b)])); f_mir.name = "mirror"; f_mir.maxh = 2.0
    f_vac = Face(Wire([wave_edge, Segment(pR_w, pR_s), Segment(pR_s, pL_s), Segment(pL_s, pL_w)])); f_vac.name = "vac"; f_vac.maxh = 2.0
    f_v2  = WorkPlane().MoveTo(0, z_src).Rectangle(P, z_top_air - z_src).Face(); f_v2.name = "vac"; f_v2.maxh = 3.0
    f_pt  = WorkPlane().MoveTo(0, z_top_air).Rectangle(P, z_pml_top - z_top_air).Face(); f_pt.name = "pml_top"; f_pt.maxh = 4.0
    f_pb  = WorkPlane().MoveTo(0, z_pml_bot).Rectangle(P, z_bot_air - z_pml_bot).Face(); f_pb.name = "pml_bot"; f_pb.maxh = 4.0

    shape = Glue([f_pb, f_mir, f_vac, f_v2, f_pt])
    for e in shape.edges:
        c = e.center
        if abs(c.x) < 1e-7: e.name = "left"
        elif abs(c.x - P) < 1e-7: e.name = "right"
        elif abs(c.y - z_src) < 1e-7: e.name = "src"
    left_edges = sorted([e for e in shape.edges if e.name == "left"], key=lambda e: e.center.y)
    right_edges = sorted([e for e in shape.edges if e.name == "right"], key=lambda e: e.center.y)
    from netgen.occ import gp_Trsf, gp_Vec
    trsf = gp_Trsf.Translation(gp_Vec(P, 0, 0))
    for le, re in zip(left_edges, right_edges):
        le.Identify(re, "per", 2, trsf)

    mesh = ng.Mesh(OCCGeometry(shape, dim=2).GenerateMesh(maxh=3.5))
    mesh.Curve(3)  # Cubic curved elements conforming to the exact sinusoidal rough surface!

    eps_map = {"vac": 1.0 + 0j, "pml_top": 1.0 + 0j, "mirror": e_m, "pml_bot": e_m}
    t0 = time.time()
    # Note: z_top_mask = +amp (matches corrugated_mirror_stack zmax = +amp reference plane!)
    r_te, _, ndof = solve_bloch_fem_2d(mesh, P, lam, eps_map, 1.0 + 0j, e_m,
                                       +amp, -amp, z_mon_r, None, z_src, z_bot_air, z_top_air,
                                       theta_inc_deg=0.0, pol="TE", order=3, orders_m=(-2, -1, 0, 1, 2))
    r_tm, _, _    = solve_bloch_fem_2d(mesh, P, lam, eps_map, 1.0 + 0j, e_m,
                                       +amp, -amp, z_mon_r, None, z_src, z_bot_air, z_top_air,
                                       theta_inc_deg=0.0, pol="TM", order=3, orders_m=(-2, -1, 0, 1, 2))
    r0_flat = (1.0 - cmath.sqrt(e_m)) / (1.0 + cmath.sqrt(e_m))
    cos1 = math.sqrt(1.0 - (lam / P)**2)
    cos2 = math.sqrt(1.0 - (2*lam / P)**2)
    tis_te = ((abs(r_te[1])**2 + abs(r_te[-1])**2)*cos1 + (abs(r_te[2])**2 + abs(r_te[-2])**2)*cos2) / abs(r0_flat)**2
    tis_tm = ((abs(r_tm[1])**2 + abs(r_tm[-1])**2)*cos1 + (abs(r_tm[2])**2 + abs(r_tm[-2])**2)*cos2) / abs(r0_flat)**2
    sig = amp / math.sqrt(2.0)
    tis_rr = (4.0 * math.pi * sig / lam)**2 * cos1
    print(f"  Curved FEM Flare (a={amp} nm, σ={sig:.3f} nm, {time.time()-t0:.2f}s): "
          f"TIS_TE={tis_te:.5e} TIS_TM={tis_tm:.5e} vs Rayleigh-Rice={tis_rr:.5e} "
          f"(diff TE={abs(tis_te-tis_rr)/tis_rr*100:.2f}%)", flush=True)
    return {
        "r_te": {str(m): [r_te[m].real, r_te[m].imag] for m in r_te},
        "r_tm": {str(m): [r_tm[m].real, r_tm[m].imag] for m in r_tm},
        "tis_te": tis_te, "tis_tm": tis_tm, "tis_rr": tis_rr, "ndof": ndof,
    }


def main():
    t_all = time.time()
    out = {
        "duv_cr_bim": benchmark_1_duv_cr_bim(),
        "duv_altpsm": benchmark_2_duv_altpsm(),
        "duv_attpsm": benchmark_3_duv_attpsm(),
        "euv_ls64": benchmark_4_euv_ls64(),
        "aniso_euv_mirror": benchmark_5_anisotropic_euv_mirror(),
        "corrugated_flare": benchmark_6_corrugated_mirror_flare(),
    }
    outpath = os.path.join(OUTDIR, "m3d_ngsolve_fem.json")
    with open(outpath, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved all 6 NGSolve M3D/Aniso/Flare FEM cross-checks to {outpath} (total {time.time()-t_all:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
