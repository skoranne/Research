"""Runner for solver `meep_cloak`: full-wave 2D FDTD (MEEP) check of a cylinder cloak designed on the Cloaking page.

    python3 gui/jobs/run_cloak_meep.py job.json result.json   (re-execs into ~/miniconda3/envs/pymeep if meep is missing)

params.cloak (the page's spec, lengths in um): {pol: TM|TE, lambda_um, band: [lo, hi], eps_b,
    core: {eps: [re, im], radius_um}, kind: shell | none, shell: {material: Ag | Au | {eps: [re, im]}, radius_um}}
params: resolution (px/um, default 400), npts (frequencies, default 61), pad_um (air between flux box and PML, default
    0.15), dpml_um (default 0.35), decay (field decay threshold, default 1e-7), mie: {lambda_um, sca_bare, sca_cloak}
    (optional Mie reference from /api/cloak/solve, only used to report the agreement).

Method (standard MEEP scattering recipe, 2D): an integrated line source spanning the whole cell (through the PML) launches
a broadband plane wave along +x (Ez = TM: E along the cylinder axis; Hz = TE). Run 1: empty cell -> incident intensity per
frequency and the incident fields on a closed flux box. Run 2 (bare core) and run 3 (cloaked): the box flux of the
scattered field (incident fields subtracted by load_minus_flux_data) gives sigma_sca; the flux of the total field on a
second, identical box gives -sigma_abs. sigma in um (scattering width per unit length).
Materials: Ag / Au are MEEP's own Rakic (1998) Lorentz-Drude fits (meep.materials.Ag / Au), the same parameter set as the
studio's Mie series; core and constant-eps shells are mp.Medium(epsilon, D_conductivity for Im eps at lambda0).
"""
import os, sys, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
from solver_common import *  # noqa: E402,F401,F403

reexec_with("meep", ["~/miniconda3/envs/pymeep/bin/python"])
import numpy as np  # noqa: E402
import meep as mp  # noqa: E402
from meep import materials as mpm  # noqa: E402


def const_medium(eps, lam0):
    er, ei = float(eps[0]), float(eps[1]) if len(eps) > 1 else 0.0
    if ei == 0:
        return mp.Medium(epsilon=er)
    # D-conductivity: eps(f) = er (1 + i sigma_D / (2 pi f)) -> Im eps = er sigma_D/(2 pi f0) at f0 = 1/lam0
    return mp.Medium(epsilon=er, D_conductivity=2 * math.pi * (1 / lam0) * ei / er)


def shell_medium(m, lam0):
    if isinstance(m, str):
        k = m.lower()
        if k in ("ag", "silver"):
            return mpm.Ag
        if k in ("au", "gold"):
            return mpm.Au
        raise ValueError("unknown shell material %s" % m)
    if isinstance(m, dict) and "eps" in m:
        return const_medium(m["eps"], lam0)
    raise ValueError("meep_cloak: shell material must be Ag, Au or {eps: [re, im]} (Drude shells: use the Mie page)")


def body(job, R):
    p = job.get("params") or {}
    sp = p.get("cloak")
    if not isinstance(sp, dict):
        raise ValueError("params.cloak (the cloak spec) missing")
    if sp.get("geometry", "cylinder") != "cylinder":
        raise ValueError("meep_cloak: cylinders only (2D)")
    kind = sp.get("kind", "shell")
    if kind not in ("shell", "none"):
        raise ValueError("meep_cloak: kind %s cannot be meshed (mantle = zero-thickness sheet, TO = singular anisotropic medium)" % kind)
    pol = sp.get("pol", "TM")
    lam0 = float(sp["lambda_um"])
    lo, hi = [float(x) for x in sp.get("band", [0.8 * lam0, 1.2 * lam0])]
    eps_b = float(sp.get("eps_b", 1.0))
    core = sp["core"]; a = float(core["radius_um"])
    ceps = core.get("eps", [4.0, 0.0])
    if isinstance(ceps, str):
        raise ValueError("meep_cloak: PEC core not supported in this runner")
    b = float(sp["shell"]["radius_um"]) if kind == "shell" else a
    res = param(job, "resolution", 400)
    nfrq = param(job, "npts", 61)
    pad = param(job, "pad_um", 0.15)
    dpml = param(job, "dpml_um", max(0.35, 0.5 * hi / math.sqrt(eps_b)))
    decay = param(job, "decay", 1e-7)
    Lb = b + max(3.0 / res, 0.01)                     # flux box half-size
    sx = 2 * (Lb + pad + dpml)
    cell = mp.Vector3(sx, sx)
    fmin, fmax = 1 / hi, 1 / lo
    fcen = 0.5 * (fmin + fmax); df = 1.4 * (fmax - fmin)
    comp = mp.Ez if pol == "TM" else mp.Hz
    bg = mp.Medium(epsilon=eps_b)
    src = [mp.Source(mp.GaussianSource(fcen, fwidth=df, is_integrated=True), center=mp.Vector3(-0.5 * sx + dpml),
                     size=mp.Vector3(0, sx), component=comp)]
    core_m = const_medium(ceps, lam0)
    progress("meep_cloak: %s, a = %.4f um, b = %.4f um, %s shell, band %.3f-%.3f um, res %d px/um (%.1f px across the shell), cell %.3f um (%d px)" %
             (pol, a, b, sp.get("shell", {}).get("material", "-") if kind == "shell" else "no", lo, hi, res, (b - a) * res, sx, round(sx * res)))

    def boxes(sim):
        out = []
        for c, s in ((mp.Vector3(x=-Lb), mp.Vector3(0, 2 * Lb)), (mp.Vector3(x=+Lb), mp.Vector3(0, 2 * Lb)),
                     (mp.Vector3(y=-Lb), mp.Vector3(2 * Lb, 0)), (mp.Vector3(y=+Lb), mp.Vector3(2 * Lb, 0))):
            out.append(sim.add_flux(fcen, fmax - fmin, nfrq, mp.FluxRegion(center=c, size=s)))   # exactly the band
        return out

    def net(fl):
        x1, x2, y1, y2 = [np.asarray(mp.get_fluxes(f)) for f in fl]
        return x2 - x1 + y2 - y1

    def run(geometry, empty_data=None):
        sim = mp.Simulation(resolution=res, cell_size=cell, boundary_layers=[mp.PML(dpml)], sources=src,
                            default_material=bg, geometry=geometry, k_point=mp.Vector3())
        sb = boxes(sim)                    # scattered-field box (incident subtracted)
        tb = boxes(sim)                    # total-field box (absorption)
        if empty_data is not None:
            for f, d in zip(sb, empty_data):
                sim.load_minus_flux_data(f, d)
        pt = mp.Vector3(Lb + 0.5 * pad, 0.37 * Lb)
        sim.run(until_after_sources=mp.stop_when_fields_decayed(10, comp, pt, decay))
        return sim, sb, tb

    import time as _t
    t0 = _t.time()
    sim0, sb0, tb0 = run([])
    freqs = np.asarray(mp.get_flux_freqs(sb0[0]))
    inc = np.asarray(mp.get_fluxes(sb0[0])) / (2 * Lb)       # incident intensity (flux per um through the x1 face)
    data = [sim0.get_flux_data(f) for f in sb0]
    progress("empty run: %.1f s, %d steps" % (_t.time() - t0, round(sim0.meep_time() * res * 2)))
    sim0.reset_meep()
    out = {}
    geo_bare = [mp.Cylinder(radius=a, material=core_m, height=mp.inf)]
    geo_cl = geo_bare if kind == "none" else [mp.Cylinder(radius=b, material=shell_medium(sp["shell"]["material"], lam0), height=mp.inf),
                                              mp.Cylinder(radius=a, material=core_m, height=mp.inf)]
    for lab, geo in (("bare", geo_bare), ("cloak", geo_cl)):
        t1 = _t.time()
        sim, sb, tb = run(geo, data)
        sca = net(sb) / inc
        ab = -net(tb) / inc
        out[lab] = (sca, ab)
        progress("%s run: %.1f s" % (lab, _t.time() - t1))
        sim.reset_meep()
    lam = 1 / freqs
    order = np.argsort(lam)
    lam = lam[order]
    sb_, ab_ = out["bare"][0][order], out["bare"][1][order]
    sc_, ac_ = out["cloak"][0][order], out["cloak"][1][order]
    red = 10 * np.log10(sb_ / sc_)
    series = {"sca_bare": sb_, "abs_bare": ab_, "sca_cloak": sc_, "abs_cloak": ac_, "reduction_dB": red}
    i0 = int(np.argmin(np.abs(lam - lam0)))
    M = R["metrics"]
    # interpolate at lam0
    def at(v):
        return float(np.interp(lam0, lam, v))
    M["sca_bare"] = at(sb_); M["sca_cloak"] = at(sc_); M["abs_cloak"] = at(ac_); M["reduction_dB"] = 10 * math.log10(at(sb_) / at(sc_))
    M["lambda0_um"] = lam0; M["resolution"] = res
    # min of the cloaked spectrum and the 10 dB band
    k = int(np.argmax(red)); M["lambda_best_um"] = float(lam[k]); M["reduction_best_dB"] = float(red[k])
    above = red >= 10
    if above[i0]:
        il = i0
        while il > 0 and above[il - 1]:
            il -= 1
        ir = i0
        while ir < len(lam) - 1 and above[ir + 1]:
            ir += 1
        def edge(i, j):
            return float(lam[i] + (10 - red[i]) / (red[j] - red[i]) * (lam[j] - lam[i]))
        M["band10_lo_um"] = edge(il - 1, il) if il > 0 else float(lam[0])
        M["band10_hi_um"] = edge(ir, ir + 1) if ir < len(lam) - 1 else float(lam[-1])
    mie = p.get("mie")
    if isinstance(mie, dict) and "lambda_um" in mie:
        ml = np.asarray(mie["lambda_um"], dtype=float)
        mb = np.interp(lam, ml, np.asarray(mie["sca_bare"], dtype=float))
        mc = np.interp(lam, ml, np.asarray(mie["sca_cloak"], dtype=float))
        series["mie_sca_bare"] = mb; series["mie_sca_cloak"] = mc
        series["mie_reduction_dB"] = 10 * np.log10(mb / mc)
        M["err_bare_rel_max"] = float(np.max(np.abs(sb_ - mb)) / np.max(mb))
        M["err_cloak_rel_max"] = float(np.max(np.abs(sc_ - mc)) / np.max(mc))
        M["err_abs_bare_max"] = float(np.max(np.abs(ab_)) / np.max(mb))     # core is lossless: σ_abs,bare should be 0
        M["mie_reduction_dB"] = 10 * math.log10(float(np.interp(lam0, ml, mie["sca_bare"])) / float(np.interp(lam0, ml, mie["sca_cloak"])))
        M["dB_diff_lambda0"] = M["reduction_dB"] - M["mie_reduction_dB"]
        progress("bare sigma vs Mie: max error %.2f %% of the peak; reduction at lam0: MEEP %.2f dB, Mie %.2f dB" %
                 (100 * M["err_bare_rel_max"], M["reduction_dB"], M["mie_reduction_dB"]))
    R["spectra"] = {"x": lam, "xlabel": "λ (µm)", "series": series}
    note(R, "MEEP %s 2D FDTD, %s, resolution %d px/um (%.1f px across the %.1f nm shell), flux box %.3f um, PML %.2f um; "
         "Ag/Au: meep.materials Rakic LD; subpixel averaging of the non-dispersive part only (MEEP default)" %
         (mp.__version__, "Ez (E along the axis)" if pol == "TM" else "Hz", res, (b - a) * res, 1000 * (b - a), 2 * Lb, dpml))
    progress("reduction at lambda0 = %.3f um: %.2f dB (bare %.5g um, cloak %.5g um, abs %.5g um)" %
             (lam0, M["reduction_dB"], M["sca_bare"], M["sca_cloak"], M["abs_cloak"]))


run_job(body)
