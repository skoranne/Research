"""Independent Palace-Class Galerkin FEM Cross-Verification via FEniCSx / DOLFINx 0.11.0 + Gmsh + PETSc MUMPS
on the EXACT SAME PALOMAR MZI Photonic PDE 50:50 TFLN Directional Coupler Geometry!

Generates a high-resolution conforming Gmsh 2D mesh (`tfln_dc_50_50.msh`, shared with the exported AWS Palace
`palace_tfln_dc_50_50.json` schema!), loads it directly via `dolfinx.io.gmsh`, and solves the exact complex
2D quasi-TE (Hz out-of-plane) Helmholtz equation with stretched-coordinate Cartesian PML using coupled
real/imag P2 Lagrange elements + PETSc MUMPS direct LU at BOTH WDM wavelengths (1546 nm & 1550 nm)!

Run: /Users/skoranne/GITHUB/Research/em_solvers/envs/fem_dolfinx/bin/python \
     julia/MetaFD/scripts/em_crossverify/verify_mzi_dolfinx_palace.py
"""
import json
import math
import os
import time
import numpy as np
import gmsh
from mpi4py import MPI
from petsc4py import PETSc
import ufl
from basix.ufl import element, mixed_element
from dolfinx import fem, geometry as dgeom
from dolfinx.fem.petsc import LinearProblem
from dolfinx.io import gmsh as gmshio

OUT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "results", "pramatra"))
PAL_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "..", "pramatra_asic", "out", "pde", "palace_gmsh"))
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(PAL_DIR, exist_ok=True)
OUT_JSON = os.path.join(OUT_DIR, "mzi_pde_dolfinx_palace.json")
MSH_PATH = os.path.join(PAL_DIR, "tfln_dc_50_50.msh")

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
LDC = 2.0 * LS + L50
LEAD = 2.0
DPML = 1.2
MARGIN = 1.8
HALF_X = D0 + W0 / 2.0 + MARGIN
Y_MIN = -LEAD
Y_MAX = LDC + LEAD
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


def sbend_sin(u, u0, L, x0, dx_v):
    s = min(max((u - u0) / L, 0.0), 1.0)
    x = x0 + dx_v * (s - math.sin(2.0 * math.pi * s) / (2.0 * math.pi))
    f = math.hypot(1.0, (dx_v / L) * (1.0 - math.cos(2.0 * math.pi * s)))
    return x, f


def build_gmsh_coupler_mesh(msh_path):
    """Build exact conforming Gmsh 2D OpenCASCADE mesh of the GDSII 50:50 S-bend coupler (shared with Palace!)."""
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("tfln_dc_50_50")
    occ = gmsh.model.occ

    def add_wg(sgn):
        segs = [
            (Y_MIN - DPML, 0.0, 8),
            (0.0, LS, 26),
            (LS, LS + L50, 6),
            (LS + L50, LDC, 26),
            (LDC, Y_MAX + DPML, 8),
        ]
        ys = []
        for a, b, n in segs:
            pts = np.linspace(a, b, n + 1)
            ys.extend(pts if not ys else pts[1:])
        pL, pR = [], []
        for yv in ys:
            yv = float(yv)
            if yv <= 0.0 or yv >= LDC:
                xc, hw = sgn * D0, 0.5 * W0
            elif yv < LS:
                xc, f = sbend_sin(yv, 0.0, LS, sgn * D0, sgn * (D1 - D0)); hw = 0.5 * W0 * f
            elif yv < LS + L50:
                xc, hw = sgn * D1, 0.5 * W0
            else:
                xc, f = sbend_sin(yv, LS + L50, LS, sgn * D1, sgn * (D0 - D1)); hw = 0.5 * W0 * f
            pL.append(occ.addPoint(xc - hw, yv, 0.0))
            pR.append(occ.addPoint(xc + hw, yv, 0.0))
        lines = []
        for k in range(len(ys) - 1):
            lines.append(occ.addLine(pL[k], pL[k + 1]))
        lines.append(occ.addLine(pL[-1], pR[-1]))
        for k in range(len(ys) - 1, 0, -1):
            lines.append(occ.addLine(pR[k], pR[k - 1]))
        lines.append(occ.addLine(pR[0], pL[0]))
        cl = occ.addCurveLoop(lines)
        return occ.addPlaneSurface([cl])

    outer = occ.addRectangle(-HALF_X - DPML, Y_MIN - DPML, 0.0, 2 * (HALF_X + DPML), (Y_MAX - Y_MIN) + 2 * DPML)
    sL = add_wg(-1.0)
    sR = add_wg(+1.0)
    # Interior horizontal line at y = Y_SRC across left waveguide for exact line-current modal excitation
    ps1 = occ.addPoint(-D0 - 1.2, Y_SRC, 0.0)
    ps2 = occ.addPoint(-D0 + 1.2, Y_SRC, 0.0)
    lsrc = occ.addLine(ps1, ps2)

    out_dimtags, out_map = occ.fragment([(2, outer)], [(2, sL), (2, sR), (1, lsrc)])
    occ.synchronize()

    # Classify resulting 2D surfaces: tag 2 = TFLN core, tag 1 = SiO2 cladding
    core_tags, clad_tags = [], []
    # Find which fragmented children came from sL (index 1 in tool list) and sR (index 2 in tool list)
    sL_set = {t for (d, t) in out_map[1] if d == 2}
    sR_set = {t for (d, t) in out_map[2] if d == 2}
    core_set = sL_set | sR_set
    for (d, t) in out_dimtags:
        if d == 2:
            if t in core_set:
                core_tags.append(t)
            else:
                clad_tags.append(t)
    src_edges = [t for (d, t) in out_map[3] if d == 1]

    gmsh.model.addPhysicalGroup(2, clad_tags, 1, name="cladding")
    gmsh.model.addPhysicalGroup(2, core_tags, 2, name="tfln_core")
    gmsh.model.addPhysicalGroup(1, src_edges, 10, name="src_line")

    # Fine mesh inside & near waveguides (h ~ 0.11 um), coarser in outer cladding (h ~ 0.24 um)
    f1 = gmsh.model.mesh.field.add("Distance")
    core_curves = []
    for t in core_tags:
        bd = gmsh.model.getBoundary([(2, t)], oriented=False)
        core_curves.extend([abs(b[1]) for b in bd])
    gmsh.model.mesh.field.setNumbers(f1, "CurvesList", list(set(core_curves)))
    f2 = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(f2, "InField", f1)
    gmsh.model.mesh.field.setNumber(f2, "SizeMin", 0.105)
    gmsh.model.mesh.field.setNumber(f2, "SizeMax", 0.24)
    gmsh.model.mesh.field.setNumber(f2, "DistMin", 0.35)
    gmsh.model.mesh.field.setNumber(f2, "DistMax", 1.20)
    gmsh.model.mesh.field.setAsBackgroundMesh(f2)

    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.model.mesh.generate(2)
    gmsh.write(msh_path)
    gmsh.finalize()


def eval_at_points(u_fn, pts_2d, msh):
    pts_3d = np.zeros((len(pts_2d), 3), dtype=np.float64)
    pts_3d[:, :2] = pts_2d
    bb_tree = dgeom.bb_tree(msh, msh.topology.dim)
    cands = dgeom.compute_collisions_points(bb_tree, pts_3d)
    coll = dgeom.compute_colliding_cells(msh, cands, pts_3d)
    cells = [coll.links(i)[0] for i in range(len(pts_2d))]
    return u_fn.eval(pts_3d, cells)


def solve_dolfinx_coupler(msh_path):
    t0 = time.time()
    mesh_data = gmshio.read_from_msh(msh_path, MPI.COMM_WORLD, gdim=2)
    msh, ct, ft = mesh_data.mesh, mesh_data.cell_tags, mesh_data.facet_tags

    # Coupled real/imag P2 Lagrange space for exact complex PML Helmholtz (since PETSc ScalarType=float64)
    P2 = element("Lagrange", msh.basix_cell(), 2)
    V = fem.functionspace(msh, mixed_element([P2, P2]))
    (ur, ui) = ufl.TrialFunctions(V)
    (vr, vi) = ufl.TestFunctions(V)

    # Discontinuous P0 inverse permittivity (tag 2 = TFLN core, tag 1 = SiO2 cladding)
    V0 = fem.functionspace(msh, ("DG", 0))
    inv_eps = fem.Function(V0)
    inv_eps.x.array[:] = 1.0 / (N_CLAD ** 2)
    inv_eps.x.array[ct.find(2)] = 1.0 / (N_CORE ** 2)

    # Exact stretched-coordinate Cartesian PML on all 4 sides:
    #   sx = 1 + i * sig_x,  sy = 1 + i * sig_y (quadratic ramp inside PML strip width DPML)
    #   Anisotropic PML PDE: d/dx((sy/sx)*(1/eps)*du/dx) + d/dy((sx/sy)*(1/eps)*du/dy) + k0^2 * sx * sy * u = 0
    x_c = ufl.SpatialCoordinate(msh)
    alpha_pml = 3.0
    dx_p = ufl.conditional(ufl.gt(ufl.sqrt(x_c[0] ** 2), HALF_X), (ufl.sqrt(x_c[0] ** 2) - HALF_X) / DPML, 0.0)
    dy_lo = ufl.conditional(ufl.lt(x_c[1], Y_MIN), (Y_MIN - x_c[1]) / DPML, 0.0)
    dy_hi = ufl.conditional(ufl.gt(x_c[1], Y_MAX), (x_c[1] - Y_MAX) / DPML, 0.0)
    dy_p = dy_lo + dy_hi
    sig_x = alpha_pml * dx_p ** 2
    sig_y = alpha_pml * dy_p ** 2

    # Complex ratios:
    #   px = sy / sx = (1 + i sig_y)(1 - i sig_x) / (1 + sig_x^2) = ((1 + sig_x*sig_y) + i(sig_y - sig_x)) / (1 + sig_x^2)
    #   py = sx / sy = ((1 + sig_x*sig_y) + i(sig_x - sig_y)) / (1 + sig_y^2)
    #   pz = sx * sy = (1 - sig_x*sig_y) + i(sig_x + sig_y)
    px_r = (1.0 + sig_x * sig_y) / (1.0 + sig_x ** 2)
    px_i = (sig_y - sig_x) / (1.0 + sig_x ** 2)
    py_r = (1.0 + sig_x * sig_y) / (1.0 + sig_y ** 2)
    py_i = (sig_x - sig_y) / (1.0 + sig_y ** 2)
    pz_r = 1.0 - sig_x * sig_y
    pz_i = sig_x + sig_y

    # Complex bilinear form a(u_r + i u_i, v_r + i v_i) (taking real and imag parts of complex-symmetric form!):
    #   Re[ (A_r + i A_i)(u_r + i u_i) ] = A_r u_r - A_i u_i   (tested against v_r)
    #   Im[ (A_r + i A_i)(u_r + i u_i) ] = A_i u_r + A_r u_i   (tested against v_i)
    dS = ufl.Measure("dS", domain=msh, subdomain_data=ft)

    rows = []
    ndof = int(V.dofmap.index_map.size_global)
    for lam in [LAM1, LAM2]:
        k0 = 2.0 * math.pi / lam
        neff, kap, gam, prof_fn = slab_mode_hz(N_CORE, N_CLAD, W0, lam)
        beta = k0 * neff

        def op_re(u_, v_):
            return (inv_eps * (px_r * ufl.Dx(u_, 0) * ufl.Dx(v_, 0) + py_r * ufl.Dx(u_, 1) * ufl.Dx(v_, 1))
                    - (k0 ** 2) * pz_r * u_ * v_) * ufl.dx

        def op_im(u_, v_):
            return (inv_eps * (px_i * ufl.Dx(u_, 0) * ufl.Dx(v_, 0) + py_i * ufl.Dx(u_, 1) * ufl.Dx(v_, 1))
                    - (k0 ** 2) * pz_i * u_ * v_) * ufl.dx

        a = op_re(ur, vr) - op_im(ui, vr) + op_im(ur, vi) + op_re(ui, vi)

        # Modal line-current source on interior facet tag 10 (y = Y_SRC across left guide)
        ux = x_c[0] - (-D0)
        au = ufl.sqrt(ux * ux + 1e-30)
        prof_ufl = ufl.conditional(ufl.le(au, 0.5 * W0), ufl.cos(kap * ux),
                                   math.cos(0.5 * kap * W0) * ufl.exp(-gam * (au - 0.5 * W0)))
        L = (ufl.avg(inv_eps) * prof_ufl * ufl.avg(vr)) * dS(10)

        prob = LinearProblem(
            a, L, bcs=[],
            petsc_options={"ksp_type": "preonly", "pc_type": "lu", "pc_factor_mat_solver_type": "mumps"},
            petsc_options_prefix=f"dc_{int(round(lam*1000))}_",
        )
        uh = prob.solve()
        uh_r = uh.sub(0).collapse()
        uh_i = uh.sub(1).collapse()

        eps_core, eps_clad = N_CORE ** 2, N_CLAD ** 2
        def modal_coeff(xc_port, y_val):
            us = np.linspace(-1.15, 1.15, 121)
            du = us[1] - us[0]
            pts = np.column_stack([xc_port + us, np.full_like(us, y_val)])
            vr_v = eval_at_points(uh_r, pts, msh)[:, 0]
            vi_v = eval_at_points(uh_i, pts, msh)[:, 0]
            vals = vr_v + 1j * vi_v
            ps = np.array([prof_fn(float(u_v)) for u_v in us])
            wts = np.where(np.abs(us) <= 0.5 * W0, 1.0 / eps_core, 1.0 / eps_clad)
            return np.sum(vals * ps * wts * du) / np.sum(ps * ps * wts * du)

        ya_in, yb_in = -0.60, -0.40
        dy_m = yb_in - ya_in
        a_in = (modal_coeff(-D0, yb_in) - modal_coeff(-D0, ya_in) * np.exp(-1j * beta * dy_m)) / (2j * math.sin(beta * dy_m))
        ya_o, yb_o = LDC + 0.80, LDC + 1.00
        a_bar = (modal_coeff(-D0, yb_o) - modal_coeff(-D0, ya_o) * np.exp(-1j * beta * dy_m)) / (2j * math.sin(beta * dy_m))
        a_crs = (modal_coeff(+D0, yb_o) - modal_coeff(+D0, ya_o) * np.exp(-1j * beta * dy_m)) / (2j * math.sin(beta * dy_m))

        tb = float(abs(a_bar / a_in) ** 2)
        tc = float(abs(a_crs / a_in) ** 2)
        tot = tb + tc
        kap_r = tc / max(tot, 1e-12)
        rows.append({
            "lam_nm": round(lam * 1000.0, 1), "T_bar": tb, "T_cross": tc, "tot": tot,
            "kappa": kap_r, "il_dB": float(-10.0 * math.log10(max(tot, 1e-12))),
        })
    dt = time.time() - t0
    print(f"DOLFINx 0.11.0 + MUMPS (Palace-Gmsh FEM, {dt:.1f}s, {ndof} DOFs):", flush=True)
    for r in rows:
        print(f"  lam={r['lam_nm']:.0f}nm | T_bar={r['T_bar']:.5f} T_cross={r['T_cross']:.5f} tot={r['tot']:.5f} | kappa={r['kappa']:.5f} IL={r['il_dB']:.4f} dB", flush=True)
    with open(OUT_JSON, "w") as f:
        json.dump({
            "solver": "FEniCSx / DOLFINx 0.11.0 + PETSc MUMPS (Palace-Class Galerkin FEM on shared Gmsh .msh)",
            "gmsh_msh_path": msh_path, "time_s": dt, "ndof": ndof, "rows": rows,
        }, f, indent=2)
    print(f"Wrote {OUT_JSON}", flush=True)


def build_gmsh_mzi_mesh(msh_path):
    """Build exact conforming Gmsh 2D OpenCASCADE mesh of the full 2x2 PALOMAR MZI (shared by NGSolve, DOLFINx & Palace!)."""
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("tfln_mzi_2x2")
    occ = gmsh.model.occ
    LARM = 8.0
    LMZI = 2.0 * LDC + LARM
    y_max = LMZI + LEAD

    def add_mzi_wg(sgn):
        y4 = LDC + LARM
        segs = [
            (Y_MIN - DPML, 0.0, 6),
            (0.0, LS, 22),
            (LS, LS + L50, 5),
            (LS + L50, LDC, 22),
            (LDC, y4, 18),
            (y4, y4 + LS, 22),
            (y4 + LS, y4 + LS + L50, 5),
            (y4 + LS + L50, LMZI, 22),
            (LMZI, y_max + DPML, 6),
        ]
        ys = []
        for a, b, n in segs:
            pts = np.linspace(a, b, n + 1)
            ys.extend(pts if not ys else pts[1:])
        pL, pR = [], []
        for yv in ys:
            yv = float(yv)
            if yv <= 0.0 or yv >= LMZI:
                xc, hw = sgn * D0, 0.5 * W0
            elif yv < LS:
                xc, f = sbend_sin(yv, 0.0, LS, sgn * D0, sgn * (D1 - D0)); hw = 0.5 * W0 * f
            elif yv < LS + L50:
                xc, hw = sgn * D1, 0.5 * W0
            elif yv < LDC:
                xc, f = sbend_sin(yv, LS + L50, LS, sgn * D1, sgn * (D0 - D1)); hw = 0.5 * W0 * f
            elif yv < y4:
                xc, hw = sgn * D0, 0.5 * W0
            elif yv < y4 + LS:
                xc, f = sbend_sin(yv, y4, LS, sgn * D0, sgn * (D1 - D0)); hw = 0.5 * W0 * f
            elif yv < y4 + LS + L50:
                xc, hw = sgn * D1, 0.5 * W0
            else:
                xc, f = sbend_sin(yv, y4 + LS + L50, LS, sgn * D1, sgn * (D0 - D1)); hw = 0.5 * W0 * f
            pL.append(occ.addPoint(xc - hw, yv, 0.0))
            pR.append(occ.addPoint(xc + hw, yv, 0.0))
        lines = [occ.addLine(pL[k], pL[k + 1]) for k in range(len(ys) - 1)]
        lines.append(occ.addLine(pL[-1], pR[-1]))
        lines.extend([occ.addLine(pR[k], pR[k - 1]) for k in range(len(ys) - 1, 0, -1)])
        lines.append(occ.addLine(pR[0], pL[0]))
        return occ.addPlaneSurface([occ.addCurveLoop(lines)])

    outer = occ.addRectangle(-HALF_X - DPML, Y_MIN - DPML, 0.0, 2 * (HALF_X + DPML), (y_max - Y_MIN) + 2 * DPML)
    sL = add_mzi_wg(-1.0)
    sR = add_mzi_wg(+1.0)
    out_dimtags, out_map = occ.fragment([(2, outer)], [(2, sL), (2, sR)])
    occ.synchronize()
    core_set = {t for (d, t) in out_map[1] if d == 2} | {t for (d, t) in out_map[2] if d == 2}
    core_tags = [t for (d, t) in out_dimtags if d == 2 and t in core_set]
    clad_tags = [t for (d, t) in out_dimtags if d == 2 and t not in core_set]
    gmsh.model.addPhysicalGroup(2, clad_tags, 1, name="cladding")
    gmsh.model.addPhysicalGroup(2, core_tags, 2, name="tfln_core")

    f1 = gmsh.model.mesh.field.add("Distance")
    core_curves = []
    for t in core_tags:
        core_curves.extend([abs(b[1]) for b in gmsh.model.getBoundary([(2, t)], oriented=False)])
    gmsh.model.mesh.field.setNumbers(f1, "CurvesList", list(set(core_curves)))
    f2 = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(f2, "InField", f1)
    gmsh.model.mesh.field.setNumber(f2, "SizeMin", 0.13)
    gmsh.model.mesh.field.setNumber(f2, "SizeMax", 0.30)
    gmsh.model.mesh.field.setNumber(f2, "DistMin", 0.35)
    gmsh.model.mesh.field.setNumber(f2, "DistMax", 1.20)
    gmsh.model.mesh.field.setAsBackgroundMesh(f2)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.model.mesh.generate(2)
    gmsh.write(msh_path)
    gmsh.finalize()


if __name__ == "__main__":
    build_gmsh_coupler_mesh(MSH_PATH)
    build_gmsh_mzi_mesh(os.path.join(PAL_DIR, "tfln_mzi_2x2.msh"))
    solve_dolfinx_coupler(MSH_PATH)
