"""NVIDIA cuTile (cuda.tile) versions of two RCWA kernels, checked against NumPy, timed with CuPy.

  K1 toeplitz : C[i, j] = T[G_i - G_j] (complex as planar re/im float64; gather)
  K2 stack    : per-order s/p admittance of the uniform stack (FP64 sqrt/exp/sin/cos)

    PATH=/usr/local/cuda-13.1/bin:$PATH ~/venvs/cutile/bin/python bench_cutile.py      (under the GPU lock)
Writes ../timing/backend_cutile.csv.
"""
import json, math, os, time
import numpy as np, cupy as cp
import cuda.tile as ct
from common import orders_rect, stack_ref

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = json.load(open(os.path.join(HERE, "..", "spec.json")))
TM, TN = 32, 32
TB = 128
RN = ct.RoundingMode.RN   # IEEE-rounded sqrt/div (FP64 defaults may be approximate)


@ct.kernel
def toeplitz_ct(Tr, Ti, gm, gn, Cr, Ci, W: ct.Constant[int], Dm: ct.Constant[int], Dn: ct.Constant[int]):
    bi = ct.bid(0); bj = ct.bid(1)
    gmi = ct.load(gm, index=(bi,), shape=(TM,), padding_mode=ct.PaddingMode.ZERO)
    gni = ct.load(gn, index=(bi,), shape=(TM,), padding_mode=ct.PaddingMode.ZERO)
    gmj = ct.load(gm, index=(bj,), shape=(TN,), padding_mode=ct.PaddingMode.ZERO)
    gnj = ct.load(gn, index=(bj,), shape=(TN,), padding_mode=ct.PaddingMode.ZERO)
    idx = (ct.expand_dims(gmi, 1) - ct.expand_dims(gmj, 0) + Dm) * W + (ct.expand_dims(gni, 1) - ct.expand_dims(gnj, 0) + Dn)
    re = ct.gather(Tr, idx)
    im = ct.gather(Ti, idx)
    ct.store(Cr, index=(bi, bj), tile=re)
    ct.store(Ci, index=(bi, bj), tile=im)


@ct.kernel
def stack_ct(kr2, er, ei, dd, ysr_o, ysi_o, ypr_o, ypi_o, L: ct.Constant[int], w: float, sr: float, si: float):
    b = ct.bid(0)
    k = ct.load(kr2, index=(b,), shape=(TB,), padding_mode=ct.PaddingMode.ZERO)
    zero = k * 0.0

    def ckz(qr, qi):
        # principal sqrt without cancellation (evanescent orders have qr << 0), then Im(kz) >= 0
        r = ct.sqrt(qr * qr + qi * qi, rounding_mode=RN)
        s = ct.sqrt(0.5 * (r + ct.abs(qr)), rounding_mode=RN)
        sg = ct.where(qi < 0.0, -1.0, 1.0)
        pr = ct.where(qr >= 0.0, s, ct.truediv(ct.abs(qi), 2.0 * s, rounding_mode=RN))
        pim = ct.where(qr >= 0.0, ct.truediv(qi, 2.0 * s, rounding_mode=RN), sg * s)
        return ct.where(pim < 0.0, -pr, pr), ct.where(pim < 0.0, -pim, pim)

    def cdv(ar, ai, br, bi):
        den = br * br + bi * bi
        return ct.truediv(ar * br + ai * bi, den, rounding_mode=RN), ct.truediv(ai * br - ar * bi, den, rounding_mode=RN)

    qr, qi = ckz(sr * w * w - k, zero + si * w * w)
    ysr, ysi = cdv(zero + w, zero, qr, qi)
    ypr, ypi = cdv(qr, qi, zero + sr * w, zero + si * w)
    for jj in range(L):
        j = L - 1 - jj
        e_r = ct.gather(er, j); e_i = ct.gather(ei, j); d = ct.gather(dd, j)
        qr, qi = ckz(e_r * w * w - k, zero + e_i * w * w)
        zsr, zsi = cdv(zero + w, zero, qr, qi)
        zpr, zpi = cdv(qr, qi, zero + e_r * w, zero + e_i * w)
        m = ct.exp(-2.0 * d * qi)
        phr = m * ct.cos(2.0 * d * qr); phi = m * ct.sin(2.0 * d * qr)
        nr, ni = cdv(zsr - ysr, zsi - ysi, zsr + ysr, zsi + ysi)
        rr = nr * phr - ni * phi; ri = nr * phi + ni * phr
        tr, ti = cdv(1.0 - rr, -ri, 1.0 + rr, ri)
        ysr, ysi = zsr * tr - zsi * ti, zsr * ti + zsi * tr
        nr, ni = cdv(zpr - ypr, zpi - ypi, zpr + ypr, zpi + ypi)
        rr = nr * phr - ni * phi; ri = nr * phi + ni * phr
        tr, ti = cdv(1.0 - rr, -ri, 1.0 + rr, ri)
        ypr, ypi = zpr * tr - zpi * ti, zpr * ti + zpi * tr
    ct.store(ysr_o, index=(b,), tile=ysr); ct.store(ysi_o, index=(b,), tile=ysi)
    ct.store(ypr_o, index=(b,), tile=ypr); ct.store(ypi_o, index=(b,), tile=ypi)


def tm(fn, reps=10):
    fn(); cp.cuda.Device().synchronize()
    t0 = time.perf_counter()
    for _ in range(reps):
        fn()
    cp.cuda.Device().synchronize()
    return (time.perf_counter() - t0) / reps


def main():
    rows = []
    st = cp.cuda.get_current_stream()
    for M in (15, 25):
        G = orders_rect(M); N = len(G); D = 2 * M; W = 2 * D + 1
        rng = np.random.default_rng(1)
        T = rng.standard_normal((W, W)) + 1j * rng.standard_normal((W, W))
        Tr = cp.asarray(T.real.ravel()); Ti = cp.asarray(T.imag.ravel())
        gm = cp.asarray(G[:, 0]); gn = cp.asarray(G[:, 1])
        Np = (N + TM - 1) // TM * TM
        Cr = cp.zeros((Np, Np)); Ci = cp.zeros((Np, Np))
        grid = (Np // TM, Np // TN, 1)
        try:
            run = lambda: ct.launch(st, grid, toeplitz_ct, (Tr, Ti, gm, gn, Cr, Ci, W, D, D))
            t = tm(run)
            ref = T.ravel()[((G[:, 0][:, None] - G[:, 0][None, :] + D) * W + (G[:, 1][:, None] - G[:, 1][None, :] + D))]
            err = float(np.max(np.abs(cp.asnumpy(Cr[:N, :N] + 1j * Ci[:N, :N]) - ref)))
        except Exception as ex:
            t, err = float("nan"), float("nan"); print("K1 cuTile failed:", repr(ex)[:400])
        print(f"K1 toeplitz N={N}: cuTile {t*1e3:.3f} ms, err {err:.1e}")
        rows.append(("toeplitz", N, "cutile", t, err))
    k0 = 2 * math.pi / SPEC["wavelength"]
    mat = SPEC["materials"]; e = lambda m: complex(*mat[m]) ** 2
    layers = [(e(m), d) for m, d in SPEC["stack_below"]["top_to_bottom"]]
    sub = e(SPEC["stack_below"]["substrate"])
    G = orders_rect(15)
    pts = SPEC["incidence_sets"]["pupil32"]["s"]
    kr2 = np.array([(k0 * s[0] + 2 * math.pi * g[0] / 128.0) ** 2 + (k0 * s[1] + 2 * math.pi * g[1] / 128.0) ** 2
                    for s in pts for g in G])
    n = len(kr2); npad = (n + TB - 1) // TB * TB
    kd = cp.zeros(npad); kd[:n] = cp.asarray(kr2)
    er = cp.asarray([l[0].real for l in layers]); ei = cp.asarray([l[0].imag for l in layers]); dd = cp.asarray([l[1] for l in layers])
    outs = [cp.zeros(npad) for _ in range(4)]
    try:
        run = lambda: ct.launch(st, (npad // TB, 1, 1), stack_ct, (kd, er, ei, dd, *outs, len(layers), k0, sub.real, sub.imag))
        t = tm(run)
        sel = np.arange(0, n, 97)
        ref = stack_ref(kr2[sel], layers, sub, k0)
        o = [cp.asnumpy(x)[sel] for x in outs]
        err = float(np.max(np.abs(o[0] + 1j * o[1] - ref[:, 0]) + np.abs(o[2] + 1j * o[3] - ref[:, 1])))
    except Exception as ex:
        t, err = float("nan"), float("nan"); print("K2 cuTile failed:", repr(ex)[:600])
    print(f"K2 stack {n} orders x {len(layers)} layers: cuTile {t*1e3:.3f} ms, err {err:.1e}")
    rows.append(("stack", n, "cutile", t, err))
    os.makedirs(os.path.join(HERE, "..", "timing"), exist_ok=True)
    with open(os.path.join(HERE, "..", "timing", "backend_cutile.csv"), "w") as f:
        f.write(f"# cuda.tile {ct.__version__} cupy {cp.__version__}\nkernel,size,impl,seconds,err\n")
        for r in rows:
            f.write(",".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
