"""Independent MIT MEEP 1.36.0 FDTD + MPB 1.12.0 Eigenmode Cross-Verification
of the PALOMAR MZI Photonic PDE Solver GDSII Building Blocks:
  1. MPB 1.12.0 Supermode Eigenvalue Analysis of the 50:50 TFLN Directional Coupler
     (w = 0.60 um, gap = 0.30 um, n_core = 2.138, n_clad = 1.444, quasi-TE Hz out-of-plane)
     -> exact symmetric/antisymmetric neff_even, neff_odd, and CMT coupling length L_pi!
  2. MIT MEEP 1.36.0 2D FDTD of the EXACT GDSII 50:50 S-bend Directional Coupler
     (Ls = 12.0 um sin-curvature S-bend, L50 = 2.202 um, sep = 2.60 um, res = 20 px/um = 50 nm)
     at BOTH WDM Microcomb wavelengths: lambda_1 = 1546 nm & lambda_2 = 1550 nm!
  3. MIT MEEP 1.36.0 2D FDTD Sweep of the EXACT GDSII 2x2 PALOMAR MZI Optical Multiplier
     at phi = [0, pi/4, pi/2, 3pi/4, pi] (Lp = 8.0 um raised-cosine phase shifter)!

Run: /Users/skoranne/GITHUB/Research/em_solvers/envs/meep_bem/bin/python \
     julia/MetaFD/scripts/em_crossverify/verify_mzi_meep.py
"""
import json
import math
import os
import time
import numpy as np
import meep as mp
from meep import mpb

mp.verbosity(0)

OUT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "results", "pramatra"))
os.makedirs(OUT_DIR, exist_ok=True)
OUT_JSON = os.path.join(OUT_DIR, "mzi_pde_meep.json")

# Exact GDSII parameters (1:1 match with PICPDEMZI / palomar_mzi_pde_4x4.gds!)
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


def slab_neff_hz(n1, n2, w, lam):
    """Exact analytical quasi-TE (pol :H, Hz out-of-plane) fundamental slab neff matching pic_slab_mode."""
    k0 = 2.0 * math.pi / lam
    def g(ne):
        kap = k0 * math.sqrt(n1 * n1 - ne * ne)
        gam = k0 * math.sqrt(ne * ne - n2 * n2)
        return kap * w - 2.0 * math.atan((n1 * n1 / (n2 * n2)) * gam / kap)
    lo, hi = n2 * (1.0 + 1e-12), n1 * (1.0 - 1e-12)
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def solve_dn_for_phase(phi, Lp, lam):
    """Exact Newton index shift matching chip_dn() in chip2d.jl."""
    if abs(phi) < 1e-14:
        return 0.0
    e = 1e-4
    n0 = slab_neff_hz(N_CORE, N_CLAD, W0, lam)
    target = n0 + phi * lam / (2.0 * math.pi * Lp)
    df0 = (slab_neff_hz(N_CORE + e, N_CLAD, W0, lam) - slab_neff_hz(N_CORE - e, N_CLAD, W0, lam)) / (2.0 * e)
    d = (target - n0) / df0
    for _ in range(8):
        nc = max(N_CORE + d, N_CLAD + 2e-4)
        res = slab_neff_hz(nc, N_CLAD, W0, lam) - target
        if abs(res) < 1e-13:
            break
        df = (slab_neff_hz(nc + e, N_CLAD, W0, lam) - slab_neff_hz(nc - e, N_CLAD, W0, lam)) / (2.0 * e)
        d -= res / df
    return d


def sbend_sin(u, u0, L, x0, dx):
    s = min(max((u - u0) / L, 0.0), 1.0)
    x = x0 + dx * (s - math.sin(2.0 * math.pi * s) / (2.0 * math.pi))
    f = math.hypot(1.0, (dx / L) * (1.0 - math.cos(2.0 * math.pi * s)))
    return x, f


def run_mpb_supermodes():
    """MPB 1.12.0 1D cross-section supermode solver for coupled TFLN waveguides (gap = 0.30 um, Hz TE)."""
    t0 = time.time()
    geom = [
        mp.Block(mp.Vector3(W0, mp.inf, mp.inf), center=mp.Vector3(-D1, 0, 0), material=mp.Medium(index=N_CORE)),
        mp.Block(mp.Vector3(W0, mp.inf, mp.inf), center=mp.Vector3(+D1, 0, 0), material=mp.Medium(index=N_CORE)),
    ]
    ms = mpb.ModeSolver(
        geometry_lattice=mp.Lattice(size=mp.Vector3(8.0, 0, 0)),
        geometry=geom,
        default_material=mp.Medium(index=N_CLAD),
        resolution=64,
        num_bands=2,
    )
    f2 = 1.0 / LAM2
    # find_k solves for k_y (propagation constant along y) at frequency f2 for TE (Hz out of plane = EVEN_Z? No: in MPB 1D along x,
    # propagating along z -> find_k along y uses TE = Hz! Wait: in MPB, parity mp.ODD_Y + mp.EVEN_Z -> let's use find_k with p = mp.NO_PARITY & filter Hz!)
    # Even simpler: in MPB 2D cross-section with k along z, TE-like slab (Ex, Ey, Hz -> H parallel to z? No! Hz out of slab plane is along z when slab is in xy!)
    # Wait: in 1D along x, propagation along y -> out-of-plane is z! So Hz is TE (mp.TE in MPB: H along z, E in xy plane!).
    ks = ms.find_k(mp.TE, f2, 1, 2, mp.Vector3(0, 1, 0), 1e-6, N_CLAD * f2, N_CLAD * f2, N_CORE * f2)
    neffs = sorted([k * LAM2 for k in ks], reverse=True)
    dneff = neffs[0] - neffs[1]
    L_pi = LAM2 / (2.0 * dneff)
    # Single isolated waveguide neff check vs analytic pic_slab_mode
    ms1 = mpb.ModeSolver(
        geometry_lattice=mp.Lattice(size=mp.Vector3(8.0, 0, 0)),
        geometry=[mp.Block(mp.Vector3(W0, mp.inf, mp.inf), center=mp.Vector3(0, 0, 0), material=mp.Medium(index=N_CORE))],
        default_material=mp.Medium(index=N_CLAD),
        resolution=64,
        num_bands=1,
    )
    k_iso = ms1.find_k(mp.TE, f2, 1, 1, mp.Vector3(0, 1, 0), 1e-6, N_CLAD * f2, N_CLAD * f2, N_CORE * f2)[0]
    neff_mpb = k_iso * LAM2
    neff_ana = slab_neff_hz(N_CORE, N_CLAD, W0, LAM2)
    res = {
        "time_s": time.time() - t0,
        "neff_single_mpb": float(neff_mpb),
        "neff_single_analytic": float(neff_ana),
        "neff_single_err": float(abs(neff_mpb - neff_ana)),
        "neff_even": float(neffs[0]),
        "neff_odd": float(neffs[1]),
        "delta_neff": float(dneff),
        "L_pi_um": float(L_pi),
        "L_50_straight_cmt_um": float(0.5 * L_pi),
    }
    print(f"MPB 1.12.0 Supermodes ({res['time_s']:.2f}s): neff_iso={neff_mpb:.6f} (ana={neff_ana:.6f}, err={res['neff_single_err']:.2e}) | "
          f"n_even={neffs[0]:.6f}, n_odd={neffs[1]:.6f}, L_pi={L_pi:.4f} um", flush=True)
    return res


def build_sbend_prism(x_start, y_start, x_end, y_end, w, mat, npts=40):
    """Exact smooth S-bend polygon prism for MEEP matching pic_sbend(shape=:sin) identically!"""
    dx = x_end - x_start
    dy = y_end - y_start
    left_pts, right_pts = [], []
    for k in range(npts + 1):
        u = y_start + dy * (k / npts)
        xc, f = sbend_sin(u, y_start, dy, x_start, dx)
        hw = 0.5 * w * f
        left_pts.append(mp.Vector3(xc - hw, u))
        right_pts.append(mp.Vector3(xc + hw, u))
    verts = left_pts + list(reversed(right_pts))
    return mp.Prism(verts, height=mp.inf, material=mat)


def run_meep_straight_ref(res=20):
    """Reference straight waveguide transmission in MEEP for exact normalized S-parameters."""
    dpml = 0.8
    Sx = 4.6 + 2 * dpml
    Sy = 8.0 + 2 * dpml
    mat_core = mp.Medium(index=N_CORE)
    mat_clad = mp.Medium(index=N_CLAD)
    f0 = 0.5 * (1.0 / LAM1 + 1.0 / LAM2)
    df = 0.08 * f0
    freqs = [1.0 / LAM1, 1.0 / LAM2]
    src = [mp.EigenModeSource(
        src=mp.GaussianSource(f0, fwidth=df),
        center=mp.Vector3(0.0, -Sy / 2 + dpml + 0.8),
        size=mp.Vector3(2.4, 0),
        direction=mp.Y,
        eig_band=1,
        eig_parity=mp.EVEN_Z,
        eig_match_freq=True,
    )]
    geom = [mp.Block(mp.Vector3(W0, mp.inf, mp.inf), center=mp.Vector3(0, 0), material=mat_core)]
    sim = mp.Simulation(
        cell_size=mp.Vector3(Sx, Sy),
        boundary_layers=[mp.PML(dpml)],
        geometry=geom,
        default_material=mat_clad,
        sources=src,
        resolution=res,
        eps_averaging=True,
    )
    mon = sim.add_mode_monitor(freqs, mp.ModeRegion(center=mp.Vector3(0.0, Sy / 2 - dpml - 1.0), size=mp.Vector3(2.4, 0)))
    sim.run(until_after_sources=mp.stop_when_fields_decayed(20, mp.Hz, mp.Vector3(0.0, Sy / 2 - dpml - 1.0), 1e-6))
    coeff = sim.get_eigenmode_coefficients(mon, [1], eig_parity=mp.EVEN_Z).alpha[0, :, 0]
    return np.abs(coeff) ** 2


def run_meep_coupler(ref_p, res=20):
    """MIT MEEP 1.36.0 2D FDTD of the exact GDSII 50:50 S-bend directional coupler."""
    t0 = time.time()
    dpml = 0.8
    lead = 1.8
    Ldc = 2.0 * LS + L50
    Sx = 2.0 * (dpml + 1.6 + D0 + W0 / 2.0)
    Sy = 2.0 * (dpml + lead) + Ldc
    y0 = -0.5 * Ldc
    y1 = y0 + LS
    y2 = y1 + L50
    y3 = y2 + LS

    mat_core = mp.Medium(index=N_CORE)
    mat_clad = mp.Medium(index=N_CLAD)
    geom = [
        # Input & output leads
        mp.Block(mp.Vector3(W0, lead + dpml + 1.0), center=mp.Vector3(-D0, y0 - 0.5 * (lead + dpml + 1.0)), material=mat_core),
        mp.Block(mp.Vector3(W0, lead + dpml + 1.0), center=mp.Vector3(+D0, y0 - 0.5 * (lead + dpml + 1.0)), material=mat_core),
        mp.Block(mp.Vector3(W0, lead + dpml + 1.0), center=mp.Vector3(-D0, y3 + 0.5 * (lead + dpml + 1.0)), material=mat_core),
        mp.Block(mp.Vector3(W0, lead + dpml + 1.0), center=mp.Vector3(+D0, y3 + 0.5 * (lead + dpml + 1.0)), material=mat_core),
        # Straight coupling region
        mp.Block(mp.Vector3(W0, L50 + 0.04), center=mp.Vector3(-D1, 0.5 * (y1 + y2)), material=mat_core),
        mp.Block(mp.Vector3(W0, L50 + 0.04), center=mp.Vector3(+D1, 0.5 * (y1 + y2)), material=mat_core),
        # 4 exact sin-curvature S-bends
        build_sbend_prism(-D0, y0, -D1, y1, W0, mat_core),
        build_sbend_prism(+D0, y0, +D1, y1, W0, mat_core),
        build_sbend_prism(-D1, y2, -D0, y3, W0, mat_core),
        build_sbend_prism(+D1, y2, +D0, y3, W0, mat_core),
    ]
    f0 = 0.5 * (1.0 / LAM1 + 1.0 / LAM2)
    df = 0.08 * f0
    freqs = [1.0 / LAM1, 1.0 / LAM2]
    src = [mp.EigenModeSource(
        src=mp.GaussianSource(f0, fwidth=df),
        center=mp.Vector3(-D0, y0 - lead + 0.6),
        size=mp.Vector3(2.2, 0),
        direction=mp.Y,
        eig_band=1,
        eig_parity=mp.EVEN_Z,
        eig_match_freq=True,
    )]
    sim = mp.Simulation(
        cell_size=mp.Vector3(Sx, Sy),
        boundary_layers=[mp.PML(dpml)],
        geometry=geom,
        default_material=mat_clad,
        sources=src,
        resolution=res,
        eps_averaging=True,
    )
    m_bar = sim.add_mode_monitor(freqs, mp.ModeRegion(center=mp.Vector3(-D0, y3 + lead - 0.8), size=mp.Vector3(2.2, 0)))
    m_crs = sim.add_mode_monitor(freqs, mp.ModeRegion(center=mp.Vector3(+D0, y3 + lead - 0.8), size=mp.Vector3(2.2, 0)))
    sim.run(until_after_sources=mp.stop_when_fields_decayed(25, mp.Hz, mp.Vector3(+D0, y3 + lead - 0.8), 1e-6))
    a_bar = sim.get_eigenmode_coefficients(m_bar, [1], eig_parity=mp.EVEN_Z).alpha[0, :, 0]
    a_crs = sim.get_eigenmode_coefficients(m_crs, [1], eig_parity=mp.EVEN_Z).alpha[0, :, 0]
    rows = []
    for fi, lam in enumerate([LAM1, LAM2]):
        tb = float(abs(a_bar[fi]) ** 2 / ref_p[fi])
        tc = float(abs(a_crs[fi]) ** 2 / ref_p[fi])
        tot = tb + tc
        kap = tc / max(tot, 1e-12)
        rows.append({
            "lam_nm": round(lam * 1000.0, 1),
            "T_bar": tb, "T_cross": tc, "tot": tot, "kappa": kap,
            "il_dB": float(-10.0 * math.log10(max(tot, 1e-12))),
        })
    dt = time.time() - t0
    print(f"MEEP 1.36.0 50:50 Coupler ({dt:.1f}s, res={res} px/um = {1000/res:.0f} nm):", flush=True)
    for r in rows:
        print(f"  lam={r['lam_nm']:.0f}nm | T_bar={r['T_bar']:.5f} T_cross={r['T_cross']:.5f} tot={r['tot']:.5f} | kappa={r['kappa']:.5f} IL={r['il_dB']:.4f} dB", flush=True)
    return {"time_s": dt, "res_px_um": res, "rows": rows}


def run_meep_mzi_sweep(ref_p, res=20):
    """MIT MEEP 1.36.0 2D FDTD sweep of the exact GDSII 2x2 PALOMAR MZI Multiplier at 5 phases."""
    t0 = time.time()
    phis = [0.0, math.pi / 4.0, math.pi / 2.0, 3.0 * math.pi / 4.0, math.pi]
    dpml = 0.8
    lead = 1.8
    Ldc = 2.0 * LS + L50
    Lmzi = 2.0 * Ldc + LARM
    Sx = 2.0 * (dpml + 1.6 + D0 + W0 / 2.0)
    Sy = 2.0 * (dpml + lead) + Lmzi
    y0 = -0.5 * Lmzi
    y1, y2, y3 = y0 + LS, y0 + LS + L50, y0 + Ldc
    y4 = y3 + LARM
    y5, y6, y7 = y4 + LS, y4 + LS + L50, y4 + Ldc

    mat_core = mp.Medium(index=N_CORE)
    mat_clad = mp.Medium(index=N_CLAD)
    f0 = 0.5 * (1.0 / LAM1 + 1.0 / LAM2)
    df = 0.08 * f0
    freqs = [1.0 / LAM1, 1.0 / LAM2]

    rows = []
    for phi in phis:
        dn = solve_dn_for_phase(phi, LARM, LAM2)
        # Smooth 16-slice raised-cosine phase section on left arm [y3, y4] (exact match to chip_phase_weights!)
        nsl = 16
        ys_sl = np.linspace(y3, y4, nsl + 1)
        yc_sl = 0.5 * (ys_sl[:-1] + ys_sl[1:])
        ramp = min(0.4, LARM / 10.0)
        ws_rc = []
        for yv in yc_sl:
            if yv < y3 + ramp:
                ws_rc.append(0.5 * (1.0 - math.cos(math.pi * (yv - y3) / ramp)))
            elif yv > y4 - ramp:
                ws_rc.append(0.5 * (1.0 - math.cos(math.pi * (y4 - yv) / ramp)))
            else:
                ws_rc.append(1.0)
        dy_sl = LARM / nsl
        ws_rc = np.array(ws_rc) * (LARM / (np.sum(ws_rc) * dy_sl))

        geom = [
            mp.Block(mp.Vector3(W0, lead + dpml + 1.0), center=mp.Vector3(-D0, y0 - 0.5 * (lead + dpml + 1.0)), material=mat_core),
            mp.Block(mp.Vector3(W0, lead + dpml + 1.0), center=mp.Vector3(+D0, y0 - 0.5 * (lead + dpml + 1.0)), material=mat_core),
            mp.Block(mp.Vector3(W0, lead + dpml + 1.0), center=mp.Vector3(-D0, y7 + 0.5 * (lead + dpml + 1.0)), material=mat_core),
            mp.Block(mp.Vector3(W0, lead + dpml + 1.0), center=mp.Vector3(+D0, y7 + 0.5 * (lead + dpml + 1.0)), material=mat_core),
            # Coupler 1
            mp.Block(mp.Vector3(W0, L50 + 0.04), center=mp.Vector3(-D1, 0.5 * (y1 + y2)), material=mat_core),
            mp.Block(mp.Vector3(W0, L50 + 0.04), center=mp.Vector3(+D1, 0.5 * (y1 + y2)), material=mat_core),
            build_sbend_prism(-D0, y0, -D1, y1, W0, mat_core),
            build_sbend_prism(+D0, y0, +D1, y1, W0, mat_core),
            build_sbend_prism(-D1, y2, -D0, y3, W0, mat_core),
            build_sbend_prism(+D1, y2, +D0, y3, W0, mat_core),
            # Right arm (unmodulated)
            mp.Block(mp.Vector3(W0, LARM + 0.04), center=mp.Vector3(+D0, 0.5 * (y3 + y4)), material=mat_core),
            # Coupler 2
            mp.Block(mp.Vector3(W0, L50 + 0.04), center=mp.Vector3(-D1, 0.5 * (y5 + y6)), material=mat_core),
            mp.Block(mp.Vector3(W0, L50 + 0.04), center=mp.Vector3(+D1, 0.5 * (y5 + y6)), material=mat_core),
            build_sbend_prism(-D0, y4, -D1, y5, W0, mat_core),
            build_sbend_prism(+D0, y4, +D1, y5, W0, mat_core),
            build_sbend_prism(-D1, y6, -D0, y7, W0, mat_core),
            build_sbend_prism(+D1, y6, +D0, y7, W0, mat_core),
        ]
        # Left arm raised-cosine phase section
        for k in range(nsl):
            nc_k = N_CORE + dn * float(ws_rc[k])
            geom.append(mp.Block(mp.Vector3(W0, dy_sl + 0.01), center=mp.Vector3(-D0, float(yc_sl[k])), material=mp.Medium(index=nc_k)))

        src = [mp.EigenModeSource(
            src=mp.GaussianSource(f0, fwidth=df),
            center=mp.Vector3(-D0, y0 - lead + 0.6),
            size=mp.Vector3(2.2, 0),
            direction=mp.Y,
            eig_band=1,
            eig_parity=mp.EVEN_Z,
            eig_match_freq=True,
        )]
        sim = mp.Simulation(
            cell_size=mp.Vector3(Sx, Sy),
            boundary_layers=[mp.PML(dpml)],
            geometry=geom,
            default_material=mat_clad,
            sources=src,
            resolution=res,
            eps_averaging=True,
        )
        m_bar = sim.add_mode_monitor(freqs, mp.ModeRegion(center=mp.Vector3(-D0, y7 + lead - 0.8), size=mp.Vector3(2.2, 0)))
        m_crs = sim.add_mode_monitor(freqs, mp.ModeRegion(center=mp.Vector3(+D0, y7 + lead - 0.8), size=mp.Vector3(2.2, 0)))
        sim.run(until_after_sources=mp.stop_when_fields_decayed(25, mp.Hz, mp.Vector3(-D0, y7 + lead - 0.8), 1e-6))
        a_bar = sim.get_eigenmode_coefficients(m_bar, [1], eig_parity=mp.EVEN_Z).alpha[0, :, 0]
        a_crs = sim.get_eigenmode_coefficients(m_crs, [1], eig_parity=mp.EVEN_Z).alpha[0, :, 0]
        tb = float(abs(a_bar[1]) ** 2 / ref_p[1])
        tc = float(abs(a_crs[1]) ** 2 / ref_p[1])
        ec = math.cos(phi / 2.0) ** 2
        eb = math.sin(phi / 2.0) ** 2
        rows.append({
            "phi_rad": phi, "phi_pi": phi / math.pi,
            "T_cross": tc, "T_bar": tb, "tot": tb + tc,
            "exp_cross": ec, "exp_bar": eb, "err_cross": abs(tc - ec),
            "T_cross_1546": float(abs(a_crs[0]) ** 2 / ref_p[0]),
        })
        print(f"  MEEP MZI phi={phi/math.pi:.2f}*pi | T_cross={tc:.5f} (exact {ec:.5f}, err={abs(tc-ec):.5f}) | T_bar={tb:.5f} | tot={tb+tc:.5f}", flush=True)
    dt = time.time() - t0
    max_err = max(r["err_cross"] for r in rows)
    print(f"MEEP 1.36.0 MZI Sweep complete in {dt:.1f}s | max |T_cross - cos^2(phi/2)| = {max_err:.5f}", flush=True)
    return {"time_s": dt, "res_px_um": res, "max_err": max_err, "rows": rows}


if __name__ == "__main__":
    mpb_res = run_mpb_supermodes()
    ref_p = run_meep_straight_ref(res=20)
    dc_res = run_meep_coupler(ref_p, res=20)
    mzi_res = run_meep_mzi_sweep(ref_p, res=20)
    with open(OUT_JSON, "w") as f:
        json.dump({"solver": "MIT MEEP 1.36.0 + MPB 1.12.0", "mpb": mpb_res, "coupler": dc_res, "mzi": mzi_res}, f, indent=2)
    print(f"Wrote {OUT_JSON}", flush=True)
