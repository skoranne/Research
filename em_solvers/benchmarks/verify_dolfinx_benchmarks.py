"""Independent FEniCSx / DOLFINx 0.11.0 Cross-Check on Exact AWS Palace Gmsh Benchmarks:
  - Loads official AWS Palace `spheres.msh` directly via dolfinx.io.gmsh and solves 3D Laplace
    for the 2x2 Maxwell capacitance matrix (cross-check #4: Exact Smythe vs AWS Palace vs NGSolve vs DOLFINx!)
  - Loads official AWS Palace `cylinder_tet.msh` directly via dolfinx.io.gmsh and solves 3D H(curl)
    Nédélec Maxwell eigenmodes via SLEPc Krylov-Schur (cross-check #4: Exact Bessel vs Palace vs NGSolve vs DOLFINx!)

Run: em_solvers/envs/fem_dolfinx/bin/python em_solvers/benchmarks/verify_dolfinx_benchmarks.py
"""
import csv
import json
import math
import os
import time
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc
from slepc4py import SLEPc
import ufl
from dolfinx import fem, mesh as dmesh
from dolfinx.fem.petsc import assemble_matrix, assemble_vector, apply_lifting, set_bc, LinearProblem
from dolfinx.io import gmsh as gmshio

EPS0 = 8.8541878128e-12
C0 = 299_792_458.0
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
PALACE_EX = os.path.join(ROOT, "em_solvers", "repos", "palace", "examples")
PALACE_REF = os.path.join(ROOT, "em_solvers", "repos", "palace", "test", "data", "regression", "ref")
OUTDIR = os.path.join(ROOT, "julia", "MetaFD", "results", "em_benchmarks")
os.makedirs(OUTDIR, exist_ok=True)


def run_dolfinx_spheres():
    print("======================================================================")
    print("DOLFINx 0.11.0 Cross-Check 1: Exact AWS Palace `spheres.msh`")
    print("======================================================================", flush=True)
    t0 = time.time()
    msh_path = os.path.join(PALACE_EX, "spheres", "mesh", "spheres.msh")
    mesh_data = gmshio.read_from_msh(msh_path, MPI.COMM_WORLD, gdim=3)
    msh, ct, ft = mesh_data.mesh, mesh_data.cell_tags, mesh_data.facet_tags
    # Physical tags from spheres.json: 2 = farfield ground, 3 = Sphere A, 4 = Sphere B!
    V = fem.functionspace(msh, ("Lagrange", 3))
    u = ufl.TrialFunction(V); v = ufl.TestFunction(V)
    a = ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
    L = fem.Constant(msh, PETSc.ScalarType(0.0)) * v * ufl.dx

    fdim = msh.topology.dim - 1
    dofs_gnd = fem.locate_dofs_topological(V, fdim, ft.find(2))
    dofs_a   = fem.locate_dofs_topological(V, fdim, ft.find(3))
    dofs_b   = fem.locate_dofs_topological(V, fdim, ft.find(4))

    def solve_for(va, vb):
        bcs = [
            fem.dirichletbc(PETSc.ScalarType(0.0), dofs_gnd, V),
            fem.dirichletbc(PETSc.ScalarType(va), dofs_a, V),
            fem.dirichletbc(PETSc.ScalarType(vb), dofs_b, V),
        ]
        prob = LinearProblem(a, L, bcs=bcs, petsc_options={"ksp_type": "cg", "pc_type": "hypre", "ksp_rtol": 1e-10}, petsc_options_prefix="sph_")
        return prob.solve()

    phi1 = solve_for(1.0, 0.0)
    phi2 = solve_for(0.0, 1.0)
    L0 = 1.0e-2
    c11 = EPS0 * L0 * fem.assemble_scalar(fem.form(ufl.inner(ufl.grad(phi1), ufl.grad(phi1)) * ufl.dx))
    c22 = EPS0 * L0 * fem.assemble_scalar(fem.form(ufl.inner(ufl.grad(phi2), ufl.grad(phi2)) * ufl.dx))
    c12 = EPS0 * L0 * fem.assemble_scalar(fem.form(ufl.inner(ufl.grad(phi1), ufl.grad(phi2)) * ufl.dx))
    C_dx = np.array([[float(np.real(c11)), float(np.real(c12))], [float(np.real(c12)), float(np.real(c22))]])

    with open(os.path.join(PALACE_REF, "spheres", "terminal-C.csv")) as f:
        rows = list(csv.reader(f))[1:]
    C_pal = np.array([[float(rows[0][1]), float(rows[0][2])], [float(rows[1][1]), float(rows[1][2])]])
    err_pct = np.max(np.abs(C_dx - C_pal) / np.abs(C_pal)) * 100.0
    print(f"  DOLFINx H1(p=2) on EXACT Palace spheres.msh ({V.dofmap.index_map.size_global} DOFs, {time.time()-t0:.1f}s):")
    print(f"    C11={c11*1e12:.6f} pF (Palace {C_pal[0,0]*1e12:.6f}), C12={c12*1e12:.6f} pF (Palace {C_pal[0,1]*1e12:.6f}), C22={c22*1e12:.6f} pF (Palace {C_pal[1,1]*1e12:.6f})")
    print(f"    Max rel diff DOLFINx vs AWS Palace Golden = {err_pct:.4f}%", flush=True)
    return {"C_dolfinx_pF": (C_dx * 1e12).tolist(), "max_rel_err_vs_palace_pct": float(err_pct), "ndof": int(V.dofmap.index_map.size_global)}


def run_dolfinx_cylinder():
    print("\n======================================================================")
    print("DOLFINx 0.11.0 + SLEPc Cross-Check 2: Exact AWS Palace `cylinder_tet.msh`")
    print("======================================================================", flush=True)
    t0 = time.time()
    msh_path = os.path.join(PALACE_EX, "cylinder", "mesh", "cylinder_tet.msh")
    mesh_data = gmshio.read_from_msh(msh_path, MPI.COMM_WORLD, gdim=3)
    msh, ct, ft = mesh_data.mesh, mesh_data.cell_tags, mesh_data.facet_tags
    V = fem.functionspace(msh, ("N1curl", 2))
    u = ufl.TrialFunction(V); v = ufl.TestFunction(V)
    a_k = fem.form(ufl.inner(ufl.curl(u), ufl.curl(v)) * ufl.dx)
    a_m = fem.form(ufl.inner(u, v) * ufl.dx)

    fdim = msh.topology.dim - 1
    pec_facets = np.concatenate([ft.find(2), ft.find(3), ft.find(4)])
    dofs_pec = fem.locate_dofs_topological(V, fdim, pec_facets)
    bc = fem.dirichletbc(fem.Function(V), dofs_pec)

    A = assemble_matrix(a_k, bcs=[bc], diag=1e8); A.assemble()
    B = assemble_matrix(a_m, bcs=[bc], diag=1.0); B.assemble()

    eps_r = 2.08
    lam_sh = eps_r * (2.0 * math.pi * 2.5e9 * 1e-2 / C0) ** 2
    eps_sol = SLEPc.EPS().create(MPI.COMM_WORLD)
    eps_sol.setOperators(A, B)
    eps_sol.setProblemType(SLEPc.EPS.ProblemType.GHEP)
    eps_sol.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_REAL)
    eps_sol.setTarget(lam_sh)
    eps_sol.setDimensions(nev=15)
    st = eps_sol.getST()
    st.setType(SLEPc.ST.Type.SINVERT)
    st.setShift(lam_sh)
    ksp = st.getKSP()
    ksp.setType("preonly")
    pc = ksp.getPC()
    pc.setType("lu")
    pc.setFactorSolverType("mumps")
    eps_sol.solve()

    vals = sorted([float(np.real(eps_sol.getEigenvalue(i))) for i in range(eps_sol.getConverged())])
    vals = [v for v in vals if 0.1 < v < 1e4][:15]
    f_dx = [(C0 / (2.0 * math.pi * 1e-2)) * math.sqrt(v / eps_r) * 1e-9 for v in vals]

    with open(os.path.join(PALACE_REF, "cylinder", "cavity_pec", "eig.csv")) as f:
        rows = list(csv.reader(f))[1:]
    f_pal = [float(r[1]) for r in rows[:len(f_dx)]]
    errs = [abs(fd - fp) / fp * 100.0 for fd, fp in zip(f_dx, f_pal)]
    print(f"  DOLFINx N1curl(p=2) + SLEPc on EXACT Palace cylinder_tet.msh ({V.dofmap.index_map.size_global} DOFs, {time.time()-t0:.1f}s):")
    for idx in (0, 1, 3, 6, 10, min(14, len(f_dx)-1)):
        print(f"    Mode {idx+1:2d}: Palace={f_pal[idx]:.6f} GHz | DOLFINx={f_dx[idx]:.6f} GHz (diff {errs[idx]:.4f}%)")
    print(f"  15-mode max rel diff DOLFINx vs AWS Palace Golden = {max(errs):.4f}%", flush=True)
    return {"f_dolfinx_ghz": f_dx, "max_rel_err_vs_palace_pct": float(max(errs)), "ndof": int(V.dofmap.index_map.size_global)}


def main():
    out = {
        "spheres": run_dolfinx_spheres(),
        "cylinder": run_dolfinx_cylinder(),
    }
    outpath = os.path.join(OUTDIR, "dolfinx_benchmarks.json")
    with open(outpath, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved {outpath}", flush=True)


if __name__ == "__main__":
    main()
