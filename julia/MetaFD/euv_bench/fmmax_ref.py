"""FMMAX reference and timing runs for the euv_bench spec (spec.json).

    python fmmax_ref.py ref  --cases ls64_11,... --forms fft,pol --trunc 1d [--inc acc] [--out refs/]
    python fmmax_ref.py time --cases ... --forms fft --sel M=20 --inc pupil32 [--reps 3] [--stack std|opt|both]

`ref` writes refs/<case>__<form>__<label>.npz (+ one CSV per case/form with the propagating orders);
`time` appends one line per run to timing/fmmax_<host>_<platform>.csv: cold (first call, JIT + run)
and warm (median of `reps` calls) wall time for the whole batch of incidences and both polarizations.

Conventions are those of spec.json ("conventions"): FMMAX's z axis points down (layer 0 = vacuum
above the absorber, forward = into the mask); the reflected field is mapped to the z-up frame of the
spec by (Ex, Ey, Ez) -> (Ex, Ey, -Ez). Stack variants: `std` hands all 84 layers to
`scattering.stack_s_matrix` (the documented FMMAX usage); `opt` builds the 40-pair multilayer by
repeated Redheffer doubling of the Si/Mo bilayer (6 star products) and joins it to the
vacuum/absorber/Ru top (what an expert FMMAX user would do).
"""
import argparse, json, os, socket, sys, time
import numpy as np
import jax, jax.numpy as jnp

jax.config.update("jax_enable_x64", True)
import fmmax
from fmmax import basis, fmm, scattering, fields

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = json.load(open(os.path.join(HERE, "spec.json")))
FORMS = {"fft": fmm.Formulation.FFT, "pol": fmm.Formulation.POL,
         "jones_direct": fmm.Formulation.JONES_DIRECT, "jones": fmm.Formulation.JONES,
         "normal": fmm.Formulation.NORMAL}


def nidx(name):
    n, k = SPEC["materials"][name]
    return complex(n, k)


def eps(name):
    return nidx(name) ** 2


def grid_eps(case):
    """Pixel-centre sampling (spec.json conventions.pixel_grids): pixel i holds eps at ((i+1/2) Lx/nx)."""
    c = SPEC["cases"][case]
    nx, ny = c["grid"]
    xc = (np.arange(nx) + 0.5) * c["Lx"] / nx
    yc = (np.arange(ny) + 0.5) * c["Ly"] / ny if ny > 1 else np.array([0.5 * c["Ly"]])
    e = np.full((nx, ny), eps(c["background"]), dtype=complex)
    for x1, x2, y1, y2, mat in c["rects"]:
        inx = (xc >= x1) & (xc < x2)
        iny = (yc >= y1) & (yc < y2) if ny > 1 else np.ones(1, bool)
        e[np.outer(inx, iny)] = eps(mat)
    return e


def shift_phase(case, G):
    """exp(-i pi (m/nx + n/ny)) per order: undoes FMMAX's half-pixel shift of the pixel-centre grid."""
    nx, ny = SPEC["cases"][case]["grid"]
    return np.exp(-1j * np.pi * (G[:, 0] / nx + G[:, 1] / ny))


def sort_orders(G):
    G = np.asarray(G, dtype=int)
    key = np.lexsort((G[:, 1], G[:, 0], G[:, 0] ** 2 + G[:, 1] ** 2))
    return G[key]


def expansion_for(case, ttype, val):
    c = SPEC["cases"][case]
    if ttype == "1d":
        G = np.array([[m, 0] for m in range(-val, val + 1)])
        return basis.Expansion(basis_coefficients=sort_orders(G)), f"M{val}"
    if ttype == "rect":
        G = np.array([[m, n] for m in range(-val, val + 1) for n in range(-val, val + 1)])
        return basis.Expansion(basis_coefficients=sort_orders(G)), f"R{val}"
    if ttype == "circ":
        lat = basis.LatticeVectors(u=jnp.array([c["Lx"], 0.0]), v=jnp.array([0.0, c["Ly"]]))
        e = basis.generate_expansion(lat, approximate_num_terms=val, truncation=basis.Truncation.CIRCULAR)
        return basis.Expansion(basis_coefficients=sort_orders(np.asarray(e.basis_coefficients))), f"C{val}"
    raise ValueError(ttype)


def incidence_list(name):
    sets = SPEC["incidence_sets"]
    if name in SPEC["incidences"]:
        return [name], np.array([SPEC["incidences"][name]["s"]])
    v = sets[name]
    if isinstance(v, list):
        return v, np.array([SPEC["incidences"][k]["s"] for k in v])
    return [f"{name}_{i}" for i in range(len(v["s"]))], np.array(v["s"])


def polar_vectors(kx, ky, kz, k0):
    """e_s, e_p+ (upgoing) and e_p- (downgoing) per order (spec conventions)."""
    kr = np.sqrt(kx ** 2 + ky ** 2)
    small = kr <= 1e-12 * k0
    krs = np.where(small, 1.0, kr)
    ux = np.where(small, 1.0, kx / krs)
    uy = np.where(small, 0.0, ky / krs)
    es = np.stack([-uy, ux, np.zeros_like(ux)], -1).astype(complex)
    epu = np.stack([kz * ux, kz * uy, -kr * np.ones_like(kz)], -1) / k0
    epd = np.stack([-kz * ux, -kz * uy, -kr * np.ones_like(kz)], -1) / k0
    return es, epu, epd


def kz_of(kx, ky, k0, e=1.0):
    q = np.sqrt(complex(1) * (e * k0 ** 2 - kx ** 2 - ky ** 2))
    q = np.where((q.imag < 0) | ((q.imag == 0) & (q.real < 0)), -q, q)
    return q


def make_solver(case, form, expansion, stack_mode):
    """Returns (jitted fn(kvec[B,2]) -> (ex, ey) reflected Fourier amplitudes (B, N, 2pol), lattice)."""
    c = SPEC["cases"][case]
    lam = SPEC["wavelength"]
    k0 = 2 * np.pi / lam
    lat = basis.LatticeVectors(u=jnp.array([c["Lx"], 0.0]), v=jnp.array([0.0, c["Ly"]]))
    eps_grid = jnp.asarray(grid_eps(case))
    h = SPEC["absorber"]["thickness"]
    layers = SPEC["stack_below"]["top_to_bottom"]
    sub = eps(SPEC["stack_below"]["substrate"])
    formulation = FORMS[form]
    N = expansion.num_terms

    def fn(kvec):
        wl = jnp.asarray(lam)
        kw = dict(wavelength=wl, in_plane_wavevector=kvec, primitive_lattice_vectors=lat,
                  expansion=expansion, formulation=formulation)
        uni = lambda e: fmm.eigensolve_isotropic_media(permittivity=jnp.full((1, 1), e, dtype=complex), **kw)
        s_vac = uni(1.0 + 0j)
        s_abs = fmm.eigensolve_isotropic_media(permittivity=eps_grid, **kw)
        mats = {m: uni(eps(m)) for m in ("Ru", "Si", "Mo")}
        s_sub = uni(sub)
        if stack_mode == "std":
            lsr = [s_vac, s_abs] + [mats[m] for m, _ in layers] + [s_sub]
            th = [0.0, h] + [d for _, d in layers] + [0.0]
            sm = scattering.stack_s_matrix(lsr, [jnp.asarray(t) for t in th])
        else:
            top = scattering.stack_s_matrix([s_vac, s_abs, mats["Ru"]],
                                            [jnp.asarray(0.0), jnp.asarray(h), jnp.asarray(layers[0][1])])
            pair = scattering.stack_s_matrix([mats["Si"], mats["Mo"]],
                                             [jnp.asarray(layers[1][1]), jnp.asarray(layers[2][1])])
            npairs = (len(layers) - 1) // 2
            acc, p, k = None, pair, npairs
            while k:
                if k & 1:
                    acc = p if acc is None else scattering.redheffer_star_product(acc, p)
                k >>= 1
                if k:
                    p = scattering.redheffer_star_product(p, p)
            ml = scattering.append_layer(acc, s_sub, jnp.asarray(0.0))
            sm = scattering.redheffer_star_product(top, ml)
        # incident forward amplitude for s and p, order 0 (index 0 after sorting)
        tw = basis.transverse_wavevectors(kvec, lat, expansion)
        kx, ky = tw[..., 0], tw[..., 1]
        kr0 = jnp.sqrt(kx[..., 0] ** 2 + ky[..., 0] ** 2)
        small = kr0 <= 1e-12 * k0
        ux = jnp.where(small, 1.0, kx[..., 0] / jnp.where(small, 1.0, kr0))
        uy = jnp.where(small, 0.0, ky[..., 0] / jnp.where(small, 1.0, kr0))
        kz0 = jnp.sqrt(k0 ** 2 - kr0 ** 2)
        A_s = jnp.stack([-uy, ux], -1)                      # transverse (Ex, Ey)
        A_p = jnp.stack([-kz0 * ux, -kz0 * uy], -1) / k0
        mat = fields.field_conversion_matrix(s_vac)          # [-ey; ex] = mat @ a for forward waves
        m2 = jnp.stack([jnp.stack([mat[..., 0, 0], mat[..., 0, N]], -1),
                        jnp.stack([mat[..., N, 0], mat[..., N, N]], -1)], -2)   # (B, 2, 2)
        rhs = jnp.stack([jnp.stack([-A_s[..., 1], A_s[..., 0]], -1),
                         jnp.stack([-A_p[..., 1], A_p[..., 0]], -1)], -1).astype(complex)  # (B, 2, 2pol)
        a2 = jnp.linalg.solve(m2, rhs)
        a0 = jnp.zeros(kvec.shape[:-1] + (2 * N, 2), dtype=complex)
        a0 = a0.at[..., 0, :].set(a2[..., 0, :]).at[..., N, :].set(a2[..., 1, :])
        b0 = sm.s21 @ a0
        (ex, ey, ez), _ = fields.fields_from_wave_amplitudes(jnp.zeros_like(b0), b0, s_vac)
        return ex, ey, ez, kx, ky

    return jax.jit(fn), lat, k0


def run_case(case, form, expansion, kvec, stack_mode):
    fn, lat, k0 = make_solver(case, form, expansion, stack_mode)
    t0 = time.perf_counter()
    out = jax.block_until_ready(fn(jnp.asarray(kvec)))
    cold = time.perf_counter() - t0
    return fn, out, cold, k0


def postprocess(out, k0):
    ex, ey, ez_f, kx, ky = [np.asarray(o) for o in out]
    kz = kz_of(kx, ky, k0)                                   # (B, N)
    Ez = -(kx[..., None] * ex + ky[..., None] * ey) / kz[..., None]
    up = np.stack([ex, ey, Ez], -1)                          # (B, N, 2pol, 3)
    up = np.transpose(up, (0, 2, 1, 3))                      # (B, 2pol, N, 3)
    es, epu, _ = polar_vectors(kx, ky, kz, k0)               # (B, N, 3)
    rs = np.einsum("bnk,bpnk->bpn", es, up)
    rp = np.einsum("bnk,bpnk->bpn", epu, up)
    # consistency of FMMAX's own Ez (z-down frame) with the transversality Ez (z-up frame)
    ezchk = np.max(np.abs(-np.transpose(ez_f, (0, 2, 1)) - up[..., 2])) / max(np.max(np.abs(up)), 1e-300)
    return dict(up=up, rs=rs, rp=rp, kx=kx, ky=ky, kz=kz, ez_check=ezchk)


def cmd_ref(a):
    os.makedirs(a.out, exist_ok=True)
    tr = SPEC["truncations"][a.trunc]
    vals = tr["M"] if "M" in tr else tr["N"]
    if a.sel:
        vals = [int(v) for v in a.sel.split(",")]
    names, svec = incidence_list(a.inc)
    k0 = 2 * np.pi / SPEC["wavelength"]
    kvec = svec * k0
    for case in a.cases.split(","):
        for form in a.forms.split(","):
            rows = []
            for v in vals:
                exp_, label = expansion_for(case, tr["type"], v)
                fn, out, cold, k0 = run_case(case, form, exp_, kvec, a.stack)
                t0 = time.perf_counter()
                out = jax.block_until_ready(fn(jnp.asarray(kvec)))
                warm = time.perf_counter() - t0
                pp = postprocess(out, k0)
                ph = shift_phase(case, np.asarray(exp_.basis_coefficients))
                for key in ("up",):
                    pp[key] = pp[key] * ph[None, None, :, None]
                for key in ("rs", "rp"):
                    pp[key] = pp[key] * ph[None, None, :]
                fname = os.path.join(a.out, f"{case}__{form}__{label}.npz")
                np.savez_compressed(fname, orders=np.asarray(expansion_for(case, tr["type"], v)[0].basis_coefficients),
                                    num_terms=exp_.num_terms, incidences=np.array(names), s=svec,
                                    up=pp["up"], rs=pp["rs"], rp=pp["rp"], kx=pp["kx"], ky=pp["ky"], kz=pp["kz"],
                                    formulation=form, truncation=label, stack=a.stack, cold_s=cold, warm_s=warm,
                                    fmmax=fmmax.__version__, jax=jax.__version__, device=str(jax.devices()[0]))
                G = np.asarray(exp_.basis_coefficients)
                with open(fname[:-4] + ".txt", "w") as ft:
                    ft.write(f"# case={case} form={form} trunc={label} num_terms={exp_.num_terms} stack={a.stack} "
                             f"fmmax={fmmax.__version__} incidences={' '.join(names)}\n")
                    ft.write("# ib pol m n re_Ex im_Ex re_Ey im_Ey re_Ez im_Ez   (ib 1-based in the incidence list, pol 1=s 2=p)\n")
                    for b in range(len(names)):
                        for p in range(2):
                            for o in range(exp_.num_terms):
                                u = pp["up"][b, p, o]
                                ft.write(f"{b+1} {p+1} {G[o,0]} {G[o,1]} " + " ".join(f"{z.real:.17e} {z.imag:.17e}" for z in u) + "\n")
                if form != "fft":
                    from fmmax import vector
                    c = SPEC["cases"][case]
                    lat = basis.LatticeVectors(u=jnp.array([c["Lx"], 0.0]), v=jnp.array([0.0, c["Ly"]]))
                    tx, ty = vector.VECTOR_FIELD_SCHEMES[FORMS[form].value](jnp.asarray(grid_eps(case)), exp_, lat)
                    with open(fname[:-4] + ".tangent.bin", "wb") as fb:
                        fb.write(np.asarray(tx, dtype=np.complex128).T.tobytes())
                        fb.write(np.asarray(ty, dtype=np.complex128).T.tobytes())
                prop = np.abs(pp["kz"].imag) < 1e-12
                for b, nm in enumerate(names):
                    for p, pol in enumerate("sp"):
                        for o in np.nonzero(prop[b])[0]:
                            rows.append(f"{case},{form},{label},{exp_.num_terms},{nm},{pol},{G[o,0]},{G[o,1]},"
                                        f"{pp['rs'][b,p,o].real:.16e},{pp['rs'][b,p,o].imag:.16e},"
                                        f"{pp['rp'][b,p,o].real:.16e},{pp['rp'][b,p,o].imag:.16e}")
                r00 = pp["rs"][0, 0, 0]
                print(f"{case} {form} {label} N={exp_.num_terms} cold={cold:.2f}s warm={warm*1e3:.1f}ms "
                      f"rs00[{names[0]}]={r00:.8f} ezchk={pp['ez_check']:.1e}", flush=True)
            with open(os.path.join(a.out, f"{case}__{form}__{a.trunc}.csv"), "w") as f:
                f.write("case,form,trunc,num_terms,incidence,pol,m,n,re_rs,im_rs,re_rp,im_rp\n")
                f.write("\n".join(rows) + "\n")


def cmd_time(a):
    tr = SPEC["truncations"][a.trunc]
    vals = [int(v) for v in a.sel.split(",")]
    names, svec = incidence_list(a.inc)
    k0 = 2 * np.pi / SPEC["wavelength"]
    kvec = svec * k0
    os.makedirs(os.path.join(HERE, "timing"), exist_ok=True)
    plat = jax.devices()[0].platform
    fout = os.path.join(HERE, "timing", f"fmmax_{socket.gethostname().split('.')[0]}_{plat}.csv")
    new = not os.path.exists(fout)
    stacks = ["std", "opt"] if a.stack == "both" else [a.stack]
    with open(fout, "a") as f:
        if new:
            f.write("host,device,case,form,trunc,num_terms,incset,nb,stack,cold_s,warm_s_median,warm_s_min\n")
        for case in a.cases.split(","):
            for form in a.forms.split(","):
                for v in vals:
                    exp_, label = expansion_for(case, tr["type"], v)
                    for st in stacks:
                        fn, out, cold, _ = run_case(case, form, exp_, kvec, st)
                        ts = []
                        for _ in range(a.reps):
                            t0 = time.perf_counter()
                            jax.block_until_ready(fn(jnp.asarray(kvec)))
                            ts.append(time.perf_counter() - t0)
                        line = (f"{socket.gethostname().split('.')[0]},{jax.devices()[0]},{case},{form},{label},"
                                f"{exp_.num_terms},{a.inc},{len(names)},{st},{cold:.4f},{np.median(ts):.5f},{min(ts):.5f}")
                        print(line, flush=True)
                        f.write(line + "\n"); f.flush()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("cmd", choices=["ref", "time"])
    p.add_argument("--cases", required=True)
    p.add_argument("--forms", default="fft")
    p.add_argument("--trunc", default="1d")
    p.add_argument("--sel", default="")
    p.add_argument("--inc", default="acc")
    p.add_argument("--out", default=os.path.join(HERE, "refs"))
    p.add_argument("--stack", default="opt")
    p.add_argument("--reps", type=int, default=3)
    a = p.parse_args()
    {"ref": cmd_ref, "time": cmd_time}[a.cmd](a)
