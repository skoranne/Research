"""Independent High-Order Frequency-Domain FEM Cross-Verification via NGSolve 6.2.2608
(COMSOL / EMStudio-class p=3 Finite Element Helmholtz Solver + Exact Stretched-Coordinate PML)
on the EXACT SAME conforming Gmsh meshes shared with DOLFINx & AWS Palace:
  1. 50:50 TFLN Directional Coupler (`tfln_dc_50_50.msh`) at 1546 nm & 1550 nm
  2. 2x2 PALOMAR MZI Optical Multiplier (`tfln_mzi_2x2.msh`) across all 5 phases [0, pi/4, pi/2, 3pi/4, pi]!

Run: /Users/skoranne/GITHUB/Research/em_solvers/.venv/bin/python \
     julia/MetaFD/scripts/em_crossverify/verify_mzi_ngsolve.py
"""
import json
import math
import os
import time
import numpy as np
import ngsolve as ng
from ngsolve import (
    H1, BilinearForm, LinearForm, GridFunction, CoefficientFunction,
    dx, ds, grad, TaskManager, x as ng_x, y as ng_y, exp, cos, IfPos, SetNumThreads
)
from netgen.read_gmsh import ReadGmsh

SetNumThreads(8)

OUT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "results", "pramatra"))
PAL_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "..", "pramatra_asic", "out", "pde", "palace_gmsh"))
os.makedirs(OUT_DIR, exist_ok=True)
OUT_JSON = os.path.join(OUT_DIR, "mzi_pde_ngsolve.json")
DC_MSH  = os.path.join(PAL_DIR, "tfln_dc_50_50.msh")
MZI_MSH = os.path.join(PAL_DIR, "tfln_mzi_2x2.msh")

LAM1 = 1.546
LAM2 = 1.550
N_CORE = 2.138
N_CLAD = 1.444
W0 = 0.60
GAP0 = 0.30
SEP = 2.60
D0 = SEP / 2.0
D1 = (W0 + GAP0) / 2.0
LS = 12.0
L50 = 2.202
LARM = 8.0
LDC = 2.0 * LS + L50
LMZI = 2.0 * LDC + LARM
LEAD = 2.0
DPML = 1.2
MARGIN = 1.8
HALF_X = D0 + W0 / 2.0 + MARGIN
Y_MIN = -LEAD
Y_SRC = -1.2


def slab_mode_hz(n1, n2, w, lam):
    k0 = 2.0 * math.pi / lam
    def g(ne):
        kap = k0 * math.sqrt(n1 * n1 - ne * ne)
        gam = k0 * math.sqrt(ne * ne - n2 * n2)
        return kap * w - 2.0 * math.atan((n1 * n1 / (n2 * n2)) * gam / kap)
    lo, hi = n2 * (1.0 + 1e-12), n1 * (1.0 - 1e-12)
    for _ in range(140):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    ne = 0.5 * (lo + hi)
    kap = k0 * math.sqrt(n1 * n1 - ne * ne)
    gam = k0 * math.sqrt(ne * ne - n2 * n2)
    def prof(u):
        au = abs(u)
        if au <= 0.5 * w:
            return math.cos(kap * u)
        return math.cos(0.5 * kap * w) * math.exp(-gam * (au - 0.5 * w))
    return ne, kap, gam, prof


def solve_dn_for_phase(phi, Lp, lam):
    if abs(phi) < 1e-14:
        return 0.0
    e = 1e-4
    n0 = slab_mode_hz(N_CORE, N_CLAD, W0, lam)[0]
    target = n0 + phi * lam / (2.0 * math.pi * Lp)
    df0 = (slab_mode_hz(N_CORE + e, N_CLAD, W0, lam)[0] - slab_mode_hz(N_CORE - e, N_CLAD, W0, lam)[0]) / (2.0 * e)
    d = (target - n0) / df0
    for _ in range(8):
        nc = max(N_CORE + d, N_CLAD + 2e-4)
        res = slab_mode_hz(nc, N_CLAD, W0, lam)[0] - target
        if abs(res) < 1e-13:
            break
        df = (slab_mode_hz(nc + e, N_CLAD, W0, lam)[0] - slab_mode_hz(nc - e, N_CLAD, W0, lam)[0]) / (2.0 * e)
        d -= res / df
    return d


def solve_ngsolve_on_gmsh(mesh, Ldev, lam, phi_left=0.0, order=3):
    """Solve complex 2D quasi-TE (Hz) Helmholtz + exact stretched-coordinate Cartesian PML in NGSolve p=order."""
    k0 = 2.0 * math.pi / lam
    neff, kap, gam, prof_fn = slab_mode_hz(N_CORE, N_CLAD, W0, lam)
    eps_core = N_CORE ** 2
    eps_clad = N_CLAD ** 2
    y_max = Ldev + LEAD

    # Raised-cosine delta-n phase shift on left arm (x < 0, y in [LDC, LDC + LARM])
    if abs(phi_left) > 1e-12:
        dn = solve_dn_for_phase(phi_left, LARM, lam)
        ya = LDC; yb = LDC + LARM; ramp = min(0.4, LARM / 10.0)
        norm_rc = LARM / (LARM - ramp)
        w_lo = 0.5 * (1.0 - cos(math.pi * (ng_y - ya) / ramp))
        w_hi = 0.5 * (1.0 - cos(math.pi * (yb - ng_y) / ramp))
        w_rc = IfPos(ng_y - ya, IfPos(yb - ng_y,
                     IfPos((ya + ramp) - ng_y, w_lo, IfPos(ng_y - (yb - ramp), w_hi, 1.0)), 0.0), 0.0) * norm_rc
        eps_core_var = IfPos(-ng_x, (N_CORE + dn * w_rc) ** 2, eps_core)
    else:
        eps_core_var = eps_core

    inv_eps = mesh.MaterialCF({"tfln_core": 1.0 / eps_core_var, "cladding": 1.0 / eps_clad})

    # Exact stretched-coordinate Cartesian PML on all 4 sides (identical to DOLFINx!)
    alpha_pml = 3.0
    ax = IfPos(ng_x, ng_x, -ng_x)
    dx_p = IfPos(ax - HALF_X, (ax - HALF_X) / DPML, 0.0)
    dy_lo = IfPos(Y_MIN - ng_y, (Y_MIN - ng_y) / DPML, 0.0)
    dy_hi = IfPos(ng_y - y_max, (ng_y - y_max) / DPML, 0.0)
    dy_p = dy_lo + dy_hi
    sx = 1.0 + 1j * alpha_pml * dx_p * dx_p
    sy = 1.0 + 1j * alpha_pml * dy_p * dy_p
    px = sy / sx
    py = sx / sy
    pz = sx * sy

    fes = H1(mesh, order=order, complex=True)
    u, v = fes.TnT()
    du = grad(u); dv = grad(v)
    a = BilinearForm(fes, symmetric=True)
    a += (inv_eps * (px * du[0] * dv[0] + py * du[1] * dv[1]) - (k0 ** 2) * pz * u * v) * dx

    # Modal line-current source on interior Gmsh physical group "src_line" (y = Y_SRC across left guide)
    ux = ng_x - (-D0)
    au = IfPos(ux, ux, -ux)
    prof_cf = IfPos(0.5 * W0 - au, cos(kap * ux), math.cos(0.5 * kap * W0) * exp(-gam * (au - 0.5 * W0)))
    # Smooth narrow Gaussian modal sheet across y = Y_SRC (avoids any interior skeleton orientation quirk!)
    sig_y = 0.06
    win_x = IfPos(1.2 - au, 1.0, 0.0)
    src_y = exp(-((ng_y - Y_SRC) / sig_y) ** 2)
    f = LinearForm(fes)
    f += (inv_eps * prof_cf * win_x * src_y * v) * dx

    with TaskManager():
        a.Assemble()
        f.Assemble()
        gfu = GridFunction(fes)
        gfu.vec.data = a.mat.Inverse(fes.FreeDofs(), inverse="umfpack") * f.vec

    beta = k0 * neff
    def modal_coeff(xc_port, y_val):
        us = np.linspace(-1.15, 1.15, 121)
        du_v = us[1] - us[0]
        num = 0.0 + 0.0j
        den = 0.0
        for u_v in us:
            p = prof_fn(float(u_v))
            wt = (1.0 / eps_core) if abs(u_v) <= 0.5 * W0 else (1.0 / eps_clad)
            val = gfu(mesh(xc_port + float(u_v), y_val))
            num += val * p * wt * du_v
            den += p * p * wt * du_v
        return num / den

    # Forward wave separation (e^{+i beta y} damped by sx, sy = 1 + i*alpha*d^2)
    ya_in, yb_in = -0.60, -0.40
    dy_m = yb_in - ya_in
    a_in = (modal_coeff(-D0, yb_in) - modal_coeff(-D0, ya_in) * np.exp(-1j * beta * dy_m)) / (2j * math.sin(beta * dy_m))
    ya_o, yb_o = Ldev + 0.80, Ldev + 1.00
    a_bar = (modal_coeff(-D0, yb_o) - modal_coeff(-D0, ya_o) * np.exp(-1j * beta * dy_m)) / (2j * math.sin(beta * dy_m))
    a_crs = (modal_coeff(+D0, yb_o) - modal_coeff(+D0, ya_o) * np.exp(-1j * beta * dy_m)) / (2j * math.sin(beta * dy_m))

    tb = float(abs(a_bar / a_in) ** 2)
    tc = float(abs(a_crs / a_in) ** 2)
    return tb, tc, tb + tc, int(fes.ndof)


def main():
    # 1. 50:50 Coupler on the EXACT SAME Gmsh mesh used by DOLFINx & AWS Palace!
    t0 = time.time()
    mesh_dc = ng.Mesh(ReadGmsh(DC_MSH))
    dc_rows = []
    ndof_dc = 0
    for lam in [LAM1, LAM2]:
        tb, tc, tot, ndof_dc = solve_ngsolve_on_gmsh(mesh_dc, LDC, lam, phi_left=0.0, order=3)
        kap = tc / max(tot, 1e-12)
        dc_rows.append({
            "lam_nm": round(lam * 1000.0, 1), "T_bar": tb, "T_cross": tc, "tot": tot,
            "kappa": kap, "il_dB": float(-10.0 * math.log10(max(tot, 1e-12))),
        })
    dt_dc = time.time() - t0
    print(f"NGSolve 6.2.2608 p=3 FEM 50:50 Coupler ({dt_dc:.1f}s, {ndof_dc} DOFs, shared Gmsh mesh):", flush=True)
    for r in dc_rows:
        print(f"  lam={r['lam_nm']:.0f}nm | T_bar={r['T_bar']:.5f} T_cross={r['T_cross']:.5f} tot={r['tot']:.5f} | kappa={r['kappa']:.5f} IL={r['il_dB']:.4f} dB", flush=True)

    # 2. 2x2 PALOMAR MZI Multiplier across 5 phases on conforming Gmsh mesh (`tfln_mzi_2x2.msh`)!
    mzi_rows = []
    ndof_mzi = 0
    dt_mzi = 0.0
    max_err = 0.0
    if os.path.exists(MZI_MSH):
        t1 = time.time()
        mesh_mzi = ng.Mesh(ReadGmsh(MZI_MSH))
        phis = [0.0, math.pi / 4.0, math.pi / 2.0, 3.0 * math.pi / 4.0, math.pi]
        for phi in phis:
            tb, tc, tot, ndof_mzi = solve_ngsolve_on_gmsh(mesh_mzi, LMZI, LAM2, phi_left=phi, order=3)
            ec = math.cos(phi / 2.0) ** 2
            eb = math.sin(phi / 2.0) ** 2
            mzi_rows.append({
                "phi_rad": phi, "phi_pi": phi / math.pi,
                "T_cross": tc, "T_bar": tb, "tot": tot,
                "exp_cross": ec, "exp_bar": eb, "err_cross": abs(tc - ec),
            })
            print(f"  NGSolve MZI phi={phi/math.pi:.2f}*pi | T_cross={tc:.5f} (exact {ec:.5f}, err={abs(tc-ec):.5f}) | T_bar={tb:.5f} | tot={tot:.5f}", flush=True)
        dt_mzi = time.time() - t1
        max_err = max(r["err_cross"] for r in mzi_rows)
        print(f"NGSolve 6.2.2608 p=3 FEM MZI Sweep ({dt_mzi:.1f}s, {ndof_mzi} DOFs) | max |T_cross - cos^2(phi/2)| = {max_err:.5f}", flush=True)

    with open(OUT_JSON, "w") as f:
        json.dump({
            "solver": "NGSolve 6.2.2608 p=3 High-Order Frequency-Domain FEM + PML (shared Gmsh mesh)",
            "coupler": {"time_s": dt_dc, "ndof": ndof_dc, "rows": dc_rows},
            "mzi": {"time_s": dt_mzi, "ndof": ndof_mzi, "max_err": max_err, "rows": mzi_rows},
        }, f, indent=2)
    print(f"Wrote {OUT_JSON}", flush=True)
    os._exit(0)


if __name__ == "__main__":
    main()
