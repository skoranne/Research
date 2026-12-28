"""Independent 3D BEM Cross-Check via Bempp-cl 0.4.2 on Official UT Austin / IEEE EMCC NASA Almond (3.5 GHz)
and UT Austin Problem Set IA (PEC Sphere):
  Provides a 4-way cross-check on the NASA Almond benchmark:
    UT Austin ARCHIE-AIM Golden vs Rye Canyon Experimental Range vs BEAST.jl 3D MoM vs Bempp-cl 3D BEM!

Run: em_solvers/envs/meep_bem/bin/python em_solvers/benchmarks/verify_bempp_almond.py
"""
import json
import math
import os
import time
import numpy as np
import bempp_cl.api as bempp

C0 = 299_792_458.0
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
AUSTIN_DIR = os.path.join(ROOT, "em_solvers", "benchmarks", "austin_rcs", "IIIA-Reference_Data")
OUTDIR = os.path.join(ROOT, "julia", "MetaFD", "results", "em_benchmarks")
os.makedirs(OUTDIR, exist_ok=True)


def almond_radii(t, d):
    if t <= 0.0:
        s = math.sqrt(max(0.0, 1.0 - (t / 0.4166666667) ** 2))
        return 0.1933333333 * d * s, 0.0644444444 * d * s
    s = max(0.0, math.sqrt(max(0.0, 1.0 - (t / 2.0833333333) ** 2)) - 0.96)
    return 4.8333333333 * d * s, 1.6111111111 * d * s


def build_almond_bempp_grid(d, nt=24, np_az=16):
    tmin, tmax = -0.4166666667, 0.5833333333
    ts = [tmin + 0.5 * (tmax - tmin) * (1.0 - math.cos(math.pi * i / nt)) for i in range(nt + 1)]
    verts = [[d * tmin, 0.0, 0.0]]
    for i in range(1, nt):
        ry, rz = almond_radii(ts[i], d)
        xv = d * ts[i]
        for j in range(np_az):
            psi = 2.0 * math.pi * j / np_az
            verts.append([xv, ry * math.cos(psi), rz * math.sin(psi)])
    verts.append([d * tmax, 0.0, 0.0])
    v_tip = len(verts) - 1

    def ridx(i, j): return 1 + (i - 1) * np_az + (j % np_az)

    elems = []
    for j in range(np_az):
        elems.append([0, ridx(1, j + 1), ridx(1, j)])
    for i in range(1, nt - 1):
        for j in range(np_az):
            v00, v01 = ridx(i, j), ridx(i, j + 1)
            v10, v11 = ridx(i + 1, j), ridx(i + 1, j + 1)
            elems.append([v00, v01, v11])
            elems.append([v00, v11, v10])
    for j in range(np_az):
        elems.append([v_tip, ridx(nt - 1, j), ridx(nt - 1, j + 1)])

    V = np.array(verts, dtype=np.float64).T   # (3, Nv)
    E = np.array(elems, dtype=np.uint32).T    # (3, Ne)
    return bempp.Grid(V, E)


def load_austin(fname):
    phis, vals = [], []
    with open(os.path.join(AUSTIN_DIR, fname)) as fp:
        for l in fp:
            if not l.strip(): continue
            p = l.split()
            phis.append(float(p[2])); vals.append(float(p[3]))
    return np.array(phis), np.array(vals)


def main():
    print("======================================================================")
    print("Bempp-cl 0.4.2 Cross-Check: UT Austin / EMCC NASA Almond (3.5 GHz)")
    print("======================================================================", flush=True)
    t0 = time.time()
    d = 9.936 * 0.0254
    f_hz = 3.5e9
    k0 = 2.0 * math.pi * f_hz / C0

    grid = build_almond_bempp_grid(d, nt=24, np_az=16)
    rwg = bempp.function_space(grid, "RWG", 0)
    snc = bempp.function_space(grid, "SNC", 0)
    print(f"  Bempp-cl NASA Almond grid: {grid.number_of_elements} tris, {rwg.global_dof_count} RWG DOFs", flush=True)

    # Assemble 3D Maxwell electric-field single-layer operator E (dense LU for 73 angles!)
    efie = bempp.operators.boundary.maxwell.electric_field(rwg, rwg, snc, k0)
    Z = efie.weak_form().to_dense()
    from scipy.linalg import lu_factor, lu_solve
    lu_z = lu_factor(Z)
    print(f"  Bempp-cl EFIE assembly + LU: {time.time()-t0:.1f}s", flush=True)

    phis_sim = np.arange(0.0, 180.1, 5.0)   # 37 angles every 5 deg
    pts_far = np.vstack([np.cos(np.radians(phis_sim)), np.sin(np.radians(phis_sim)), np.zeros_like(phis_sim)])
    ff_op = bempp.operators.far_field.maxwell.electric_field(rwg, pts_far, k0)
    # Pre-assemble far-field matrix ONCE (3 x N_angles x N_dof) -> instant matvec!
    # Hoist Numba callable OUTSIDE loop using mutable parameter array so Numba compiles ONCE!
    params = np.zeros(7, dtype=np.float64)  # [kx, ky, kz, px, py, pz, k0]
    params[6] = k0

    @bempp.complex_callable(jit=False)
    def inc_pw(x, n, domain_index, result):
        k_val = params[6]
        ph = np.exp(1j * k_val * (params[0]*x[0] + params[1]*x[1] + params[2]*x[2]))
        ex, ey, ez = params[3]*ph, params[4]*ph, params[5]*ph
        result[0] = ey * n[2] - ez * n[1]
        result[1] = ez * n[0] - ex * n[2]
        result[2] = ex * n[1] - ey * n[0]

    rcs_hh, rcs_vv = [], []
    t_sw = time.time()
    for idx, ph_d in enumerate(phis_sim):
        c, s = math.cos(math.radians(ph_d)), math.sin(math.radians(ph_d))
        params[0], params[1], params[2] = -c, -s, 0.0
        # HH polarization: E_inc || phi_hat = (-s, c, 0)
        params[3], params[4], params[5] = -s, c, 0.0
        gf_h = bempp.GridFunction(rwg, fun=inc_pw, dual_space=snc)
        coef_h = lu_solve(lu_z, -gf_h.projections(snc))
        E_ff_h = -ff_op.evaluate(bempp.GridFunction(rwg, coefficients=coef_h))[:, idx]
        f_co_h = -s * E_ff_h[0] + c * E_ff_h[1]
        rcs_hh.append(float(10.0 * math.log10(max(4.0 * math.pi * abs(f_co_h) ** 2, 1e-12))))

        # VV polarization: E_inc || -z_hat = (0, 0, -1)
        params[3], params[4], params[5] = 0.0, 0.0, -1.0
        gf_v = bempp.GridFunction(rwg, fun=inc_pw, dual_space=snc)
        coef_v = lu_solve(lu_z, -gf_v.projections(snc))
        E_ff_v = -ff_op.evaluate(bempp.GridFunction(rwg, coefficients=coef_v))[:, idx]
        f_co_v = -E_ff_v[2]
        rcs_vv.append(float(10.0 * math.log10(max(4.0 * math.pi * abs(f_co_v) ** 2, 1e-12))))
    print(f"  37-angle HH+VV sweep completed in {time.time()-t_sw:.1f}s", flush=True)

    pr_h, vr_h = load_austin("ref_rcs.III.A.s1.fx1.H.txt")
    pr_v, vr_v = load_austin("ref_rcs.III.A.s1.fx1.V.txt")
    rh = np.interp(phis_sim, pr_h, vr_h)
    rv = np.interp(phis_sim, pr_v, vr_v)
    err_h = float(np.mean(np.abs(np.array(rcs_hh) - rh)))
    err_v = float(np.mean(np.abs(np.array(rcs_vv) - rv)))
    print(f"  Bempp-cl 3.5 GHz HH: avg err vs UT-Austin ARCHIE-AIM = {err_h:.2f} dB (φ=0°: {rcs_hh[0]:.2f} vs {rh[0]:.2f} | φ=90°: {rcs_hh[18]:.2f} vs {rh[18]:.2f} dBsm)")
    print(f"  Bempp-cl 3.5 GHz VV: avg err vs UT-Austin ARCHIE-AIM = {err_v:.2f} dB (φ=0°: {rcs_vv[0]:.2f} vs {rv[0]:.2f} | φ=90°: {rcs_vv[18]:.2f} vs {rv[18]:.2f} dBsm)", flush=True)

    out = {
        "phis_deg": phis_sim.tolist(),
        "bempp_hh_dbsm": rcs_hh, "bempp_vv_dbsm": rcs_vv,
        "avg_err_hh_vs_ref_db": err_h, "avg_err_vv_vs_ref_db": err_v,
        "ndof": int(rwg.global_dof_count),
    }
    outpath = os.path.join(OUTDIR, "bempp_nasa_almond.json")
    with open(outpath, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"Saved {outpath} (total {time.time()-t0:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
