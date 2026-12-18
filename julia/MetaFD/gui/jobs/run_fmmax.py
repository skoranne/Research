"""Runner for solver `fmmax`: FMMAX (JAX Fourier modal method, github.com/facebookresearch/fmmax) linear R / T / A spectra
of the structure document, with the full diagonal anisotropic permittivity of LiNbO3 (eigensolve_anisotropic_media,
exx / eyy / ezz grids, exy = eyx = 0).  FMMAX has no chi2: SHG is not available from this solver.

    <fmmax python> gui/jobs/run_fmmax.py job.json result.json
params: M (orders -M:M per periodic axis; 1D gratings use a custom 1D expansion), grid (pixels per period for the
        FFT of the staircased cell), formulation (fft | pol | jones_direct | normal ...), lambda_min, lambda_max, points
"""
import os, sys, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
from solver_common import *  # noqa: E402,F401,F403

os.environ.setdefault("JAX_PLATFORMS", "cpu")          # small problems; never touch the shared GPU outside the lock
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
reexec_with("fmmax", ["~/venvs/fmmax/bin/python"])
import numpy as onp  # noqa: E402
import jax  # noqa: E402
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp  # noqa: E402
from fmmax import basis, fmm, scattering, fields  # noqa: E402


def body(job, R):
    s = job["structure"]
    m = model(s)
    R["notes"] += m["notes"]
    dim = m["dim"]; Lx, Ly = m["Lx"], m["Ly"]
    patterned = m["patterned"]
    M = param(job, "M", (15 if dim == 1 else 5) if patterned else 0)
    grid = param(job, "grid", 0)
    if grid <= 0:
        if dim == 1 and patterned:
            # pick the pixel count that puts every bar edge closest to a pixel boundary (staircase error -> 0)
            edges = [e / Lx for L in m["layers"] for r in L["rects"] for e in (r[0], r[1])]
            grid = min(range(2000, 8193), key=lambda N: (max(abs(e * N - round(e * N)) for e in edges), N))
        else:
            grid = 1024 if dim == 1 else 128
    form_name = str(param(job, "formulation", "pol")).upper()
    formulation = getattr(fmm.Formulation, form_name)
    lams = lambda_grid(job, m["lam"], patterned)
    progress("fmmax: %s dim %d M=%d grid=%d formulation=%s, %d wavelengths, backend %s"
             % (m["ptype"], dim, M, grid, form_name, len(lams), jax.devices()[0]))
    plv = basis.LatticeVectors(u=Lx * basis.X, v=Ly * basis.Y)
    if dim == 1 or not patterned:
        Mx = M if patterned else 0
        coeffs = [[0, 0]] + [[sg * k, 0] for k in range(1, Mx + 1) for sg in (1, -1)]
        expansion = basis.Expansion(basis_coefficients=onp.array(coeffs, dtype=int))
        nx, ny = (grid if patterned else 1), 1
    else:
        expansion = basis.generate_expansion(plv, approximate_num_terms=(2 * M + 1) ** 2,
                                             truncation=basis.Truncation.PARALLELOGRAM)
        nx = ny = grid
    n = expansion.num_terms
    layers = list(m["layers"])
    sup, sub = m["sup"], m["sub"]
    if m["side"] == "bottom":
        layers = layers[::-1]; sup, sub = sub, sup
        note(R, "incidence from the substrate side: stack reversed")

    def solve_uniform(epsf, lam, kin):
        e = epsf(lam)
        arr = lambda v: jnp.full((1, 1), complex(v))
        return fmm.eigensolve_anisotropic_media(
            wavelength=jnp.asarray(lam), in_plane_wavevector=kin, primitive_lattice_vectors=plv,
            permittivity_xx=arr(e[0]), permittivity_xy=arr(0), permittivity_yx=arr(0), permittivity_yy=arr(e[1]),
            permittivity_zz=arr(e[2]), expansion=expansion, formulation=fmm.Formulation.FFT)

    def solve_layer(L, lam, kin):
        if not L["rects"]:
            return solve_uniform(L["bg"], lam, kin)
        g = [jnp.asarray(onp.array(eps_grid(L, lam, Lx, Ly, nx, ny, c), dtype=complex)) for c in range(3)]
        z = jnp.zeros_like(g[0])
        return fmm.eigensolve_anisotropic_media(
            wavelength=jnp.asarray(lam), in_plane_wavevector=kin, primitive_lattice_vectors=plv,
            permittivity_xx=g[0], permittivity_xy=z, permittivity_yx=z, permittivity_yy=g[1], permittivity_zz=g[2],
            expansion=expansion, formulation=formulation)

    want = 1 if m["pol"] in ("y", "s") else 0          # pick the incident mode whose order-0 field is along y (or x)

    def point(lam):
        nsup = cmath.sqrt(sup(lam)[0]).real
        kin = basis.plane_wave_in_plane_wavevector(wavelength=jnp.asarray(lam), polar_angle=jnp.asarray(m["theta"]),
                                                   azimuthal_angle=jnp.asarray(m["phi"]),
                                                   permittivity=jnp.asarray(complex(nsup ** 2)))
        s_amb = solve_uniform(sup, lam, kin); s_sub = solve_uniform(sub, lam, kin)
        sl = [s_amb] + [solve_layer(L, lam, kin) for L in layers] + [s_sub]
        th = [jnp.asarray(0.0)] + [jnp.asarray(L["d"]) for L in layers] + [jnp.asarray(0.0)]
        S = scattering.stack_s_matrix(sl, th)
        fwd = onp.zeros((2 * n, 2), dtype=complex); fwd[0, 0] = 1; fwd[n, 1] = 1
        fwd = jnp.asarray(fwd)
        (ex, ey, ez), _ = fields.fields_from_wave_amplitudes(fwd, jnp.zeros_like(fwd), s_amb)
        cy = [abs(complex(ey[0, c])) / (abs(complex(ex[0, c])) + abs(complex(ey[0, c])) + 1e-30) for c in range(2)]
        col = max(range(2), key=lambda c: cy[c]) if want == 1 else min(range(2), key=lambda c: cy[c])
        a = fwd[:, col:col + 1]
        bwd = S.s21 @ a
        tr = S.s11 @ a
        sf, sb = fields.amplitude_poynting_flux(a, bwd, s_amb)
        st, _ = fields.amplitude_poynting_flux(tr, jnp.zeros_like(tr), s_sub)
        inc = float(jnp.sum(sf).real)
        Rr = -float(jnp.sum(sb).real) / inc
        Tt = float(jnp.sum(st).real) / inc
        return Rr, Tt

    import time as _t
    t1 = _t.time()
    R0, T0_ = point(m["lam"])
    progress("λ0 = %.5f: R = %.5f T = %.5f (%.2f s incl. JAX warm-up)" % (m["lam"], R0, T0_, _t.time() - t1))
    Rs, Ts = [], []
    for k, lam in enumerate(lams):
        r, t = point(lam); Rs.append(r); Ts.append(t)
        if k % 10 == 0:
            progress("λ = %.5f  R = %.5f  T = %.5f  (%d/%d)" % (lam, r, t, k + 1, len(lams)))
    R["spectra"] = {"x": lams, "xlabel": "λ (µm)", "series": {"R": Rs, "T": Ts, "A": [1 - a - b for a, b in zip(Rs, Ts)]}}
    met = R["metrics"]
    met["R"] = R0; met["T"] = T0_; met["A"] = 1 - R0 - T0_; met["orders"] = n
    if patterned and len(lams) > 4:
        # resonance from the extremum of R relative to its edges (quasi-BIC peaks or dips)
        base = (Rs[0] + Rs[-1]) / 2
        dev = [abs(r - base) for r in Rs]
        i = max(range(len(dev)), key=lambda k: dev[k])
        if 0 < i < len(lams) - 1:
            met["lambda_res_um"] = lams[i]
    note(R, "FMMAX %s: %d Fourier orders, formulation %s, %dx%d grid per cell; LiNbO3 anisotropic (exx, eyy, ezz)"
         % (getattr(sys.modules["fmmax"], "__version__", ""), n, form_name, nx, ny))
    note(R, "FMMAX has no χ2 nonlinearity: SHG (η) is not available from this solver (linear R/T/A only)")
    R["model"] = {"dim": dim, "M": M, "orders": n, "grid": [nx, ny], "formulation": form_name}


run_job(body)
