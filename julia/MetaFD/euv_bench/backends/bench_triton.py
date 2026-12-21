"""Triton kernels for two RCWA pieces, measured against torch/cuBLAS and checked against NumPy.

  K1 toeplitz : convolution (Toeplitz) matrix C[i, j] = T[G_i - G_j] (complex128, gather; memory bound)
  K2 stack    : per-order s/p admittance of the 81-layer uniform stack (FP64 sqrt/exp/sin/cos; compute bound)
  K3 zgemm    : complex FP64 GEMM as 4 real FP64 tl.dot (vs torch.matmul complex128 = cuBLAS ZGEMM)

    ~/venvs/tlx/bin/python bench_triton.py  [N_toeplitz_M]     (under the GPU lock)
Writes ../timing/backend_triton.csv.  Inputs are generated here with the same formulas as
src/rcwa.jl (orders sorted by (m^2+n^2, m, n), stack from spec.json).
"""
import json, math, os, sys, time
import numpy as np
import torch, triton
import triton.language as tl
from triton.language.extra import libdevice
from common import orders_rect, stack_ref

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = json.load(open(os.path.join(HERE, "..", "spec.json")))
dev = "cuda"


def tm(fn, reps=10):
    fn(); torch.cuda.synchronize()
    t0 = time.perf_counter()
    for _ in range(reps):
        fn()
    torch.cuda.synchronize()
    return (time.perf_counter() - t0) / reps


# ------------------------------------------------------------------ K1 Toeplitz assembly
@triton.jit
def toeplitz_kernel(T_ptr, gm_ptr, gn_ptr, C_ptr, N, Dm, Dn, BM: tl.constexpr, BN: tl.constexpr):
    pi = tl.program_id(0); pj = tl.program_id(1)
    i = pi * BM + tl.arange(0, BM); j = pj * BN + tl.arange(0, BN)
    mi = i < N; mj = j < N
    gmi = tl.load(gm_ptr + i, mask=mi, other=0); gni = tl.load(gn_ptr + i, mask=mi, other=0)
    gmj = tl.load(gm_ptr + j, mask=mj, other=0); gnj = tl.load(gn_ptr + j, mask=mj, other=0)
    idx = (gmi[:, None] - gmj[None, :] + Dm) * (2 * Dn + 1) + (gni[:, None] - gnj[None, :] + Dn)
    m = mi[:, None] & mj[None, :]
    re = tl.load(T_ptr + 2 * idx, mask=m, other=0.0)
    im = tl.load(T_ptr + 2 * idx + 1, mask=m, other=0.0)
    off = 2 * (i[:, None] * N + j[None, :])
    tl.store(C_ptr + off, re, mask=m)
    tl.store(C_ptr + off + 1, im, mask=m)


# ------------------------------------------------------------------ K2 stack admittance
@triton.jit
def _cdiv(ar, ai, br, bi):
    den = br * br + bi * bi
    return (ar * br + ai * bi) / den, (ai * br - ar * bi) / den


@triton.jit
def _ckz(qr, qi):
    # principal sqrt without cancellation (evanescent orders have qr << 0), then Im(kz) >= 0
    r = tl.sqrt(qr * qr + qi * qi)
    s = tl.sqrt(0.5 * (r + tl.abs(qr)))
    sg = tl.where(qi < 0.0, -1.0, 1.0)
    pr = tl.where(qr >= 0.0, s, tl.abs(qi) / (2.0 * s))
    pim = tl.where(qr >= 0.0, qi / (2.0 * s), sg * s)
    flip = pim < 0.0
    return tl.where(flip, -pr, pr), tl.where(flip, -pim, pim)


@triton.jit
def stack_kernel(kr2_ptr, er_ptr, ei_ptr, d_ptr, out_ptr, n, L, w, sr, si, BLOCK: tl.constexpr):
    p = tl.program_id(0) * BLOCK + tl.arange(0, BLOCK)
    msk = p < n
    k = tl.load(kr2_ptr + p, mask=msk, other=0.0)
    qr, qi = _ckz(sr * w * w - k, si * w * w + 0.0 * k)
    ysr, ysi = _cdiv(w + 0.0 * k, 0.0 * k, qr, qi)
    ypr, ypi = _cdiv(qr, qi, sr * w + 0.0 * k, si * w + 0.0 * k)
    for jj in range(0, L):
        j = L - 1 - jj
        er = tl.load(er_ptr + j); ei = tl.load(ei_ptr + j); d = tl.load(d_ptr + j)
        qr, qi = _ckz(er * w * w - k, ei * w * w + 0.0 * k)
        zsr, zsi = _cdiv(w + 0.0 * k, 0.0 * k, qr, qi)
        zpr, zpi = _cdiv(qr, qi, er * w + 0.0 * k, ei * w + 0.0 * k)
        m = libdevice.exp(-2.0 * d * qi)
        phr = m * libdevice.cos(2.0 * d * qr); phi = m * libdevice.sin(2.0 * d * qr)
        # s
        nr, ni = _cdiv(zsr - ysr, zsi - ysi, zsr + ysr, zsi + ysi)
        rr = nr * phr - ni * phi; ri = nr * phi + ni * phr
        tr, ti = _cdiv(1.0 - rr, -ri, 1.0 + rr, ri)
        ysr = zsr * tr - zsi * ti; ysi = zsr * ti + zsi * tr
        # p
        nr, ni = _cdiv(zpr - ypr, zpi - ypi, zpr + ypr, zpi + ypi)
        rr = nr * phr - ni * phi; ri = nr * phi + ni * phr
        tr, ti = _cdiv(1.0 - rr, -ri, 1.0 + rr, ri)
        ypr = zpr * tr - zpi * ti; ypi = zpr * ti + zpi * tr
    tl.store(out_ptr + 4 * p, ysr, mask=msk); tl.store(out_ptr + 4 * p + 1, ysi, mask=msk)
    tl.store(out_ptr + 4 * p + 2, ypr, mask=msk); tl.store(out_ptr + 4 * p + 3, ypi, mask=msk)


# ------------------------------------------------------------------ K3 complex FP64 GEMM via 4 real dots
@triton.jit
def zgemm_kernel(Ar, Ai, Br, Bi, Cr, Ci, N, BM: tl.constexpr, BN: tl.constexpr, BK: tl.constexpr):
    pi = tl.program_id(0); pj = tl.program_id(1)
    rm = pi * BM + tl.arange(0, BM); rn = pj * BN + tl.arange(0, BN); rk = tl.arange(0, BK)
    accr = tl.zeros((BM, BN), dtype=tl.float64); acci = tl.zeros((BM, BN), dtype=tl.float64)
    for k0 in range(0, N, BK):
        ka = k0 + rk
        ma = (rm[:, None] < N) & (ka[None, :] < N); mb = (ka[:, None] < N) & (rn[None, :] < N)
        ar = tl.load(Ar + rm[:, None] * N + ka[None, :], mask=ma, other=0.0)
        ai = tl.load(Ai + rm[:, None] * N + ka[None, :], mask=ma, other=0.0)
        br = tl.load(Br + ka[:, None] * N + rn[None, :], mask=mb, other=0.0)
        bi = tl.load(Bi + ka[:, None] * N + rn[None, :], mask=mb, other=0.0)
        accr += tl.dot(ar, br) - tl.dot(ai, bi)
        acci += tl.dot(ar, bi) + tl.dot(ai, br)
    mc = (rm[:, None] < N) & (rn[None, :] < N)
    tl.store(Cr + rm[:, None] * N + rn[None, :], accr, mask=mc)
    tl.store(Ci + rm[:, None] * N + rn[None, :], acci, mask=mc)


def main():
    rows = []
    gpu = torch.cuda.get_device_name()
    # K1
    for M in (15, 25):
        G = orders_rect(M); N = len(G); D = 2 * M
        rng = np.random.default_rng(1)
        T = rng.standard_normal((2 * D + 1, 2 * D + 1)) + 1j * rng.standard_normal((2 * D + 1, 2 * D + 1))
        Td = torch.from_numpy(T.ravel().astype(np.complex128)).to(dev)
        gm = torch.from_numpy(G[:, 0].copy()).to(dev); gn = torch.from_numpy(G[:, 1].copy()).to(dev)
        C = torch.empty((N, N), dtype=torch.complex128, device=dev)
        Tf = torch.view_as_real(Td).reshape(-1); Cf = torch.view_as_real(C).reshape(-1)
        grid = (triton.cdiv(N, 64), triton.cdiv(N, 64))
        run = lambda: toeplitz_kernel[grid](Tf, gm, gn, Cf, N, D, D, BM=64, BN=64)
        t = tm(run)
        # torch reference: advanced indexing gather (what a framework would do)
        idx = ((gm[:, None] - gm[None, :] + D) * (2 * D + 1) + (gn[:, None] - gn[None, :] + D)).long()
        tt = tm(lambda: Td[idx])
        ref = T.ravel()[((G[:, 0][:, None] - G[:, 0][None, :] + D) * (2 * D + 1) + (G[:, 1][:, None] - G[:, 1][None, :] + D))]
        err = float(np.max(np.abs(C.cpu().numpy() - ref)))
        gbs = N * N * 16 / t / 1e9
        print(f"K1 toeplitz N={N}: triton {t*1e3:.3f} ms ({gbs:.0f} GB/s written), torch gather {tt*1e3:.3f} ms, err {err:.1e}")
        rows.append(("toeplitz", N, "triton", t, err)); rows.append(("toeplitz", N, "torch_gather", tt, 0.0))
    # K2
    k0 = 2 * math.pi / SPEC["wavelength"]
    mat = SPEC["materials"]; e = lambda m: complex(*mat[m]) ** 2
    layers = [(e(m), d) for m, d in SPEC["stack_below"]["top_to_bottom"]]
    sub = e(SPEC["stack_below"]["substrate"])
    G = orders_rect(15)
    pts = SPEC["incidence_sets"]["pupil32"]["s"]
    kr2 = np.array([(k0 * s[0] + 2 * math.pi * g[0] / 128.0) ** 2 + (k0 * s[1] + 2 * math.pi * g[1] / 128.0) ** 2
                    for s in pts for g in G])
    n = len(kr2)
    er = torch.tensor([l[0].real for l in layers], dtype=torch.float64, device=dev)
    ei = torch.tensor([l[0].imag for l in layers], dtype=torch.float64, device=dev)
    dd = torch.tensor([l[1] for l in layers], dtype=torch.float64, device=dev)
    kd = torch.from_numpy(kr2).to(dev); out = torch.empty(4 * n, dtype=torch.float64, device=dev)
    run = lambda: stack_kernel[(triton.cdiv(n, 128),)](kd, er, ei, dd, out, n, len(layers), k0, sub.real, sub.imag, BLOCK=128)
    t = tm(run)
    o = out.cpu().numpy().reshape(n, 4)
    sel = np.arange(0, n, 97)
    ref = stack_ref(kr2[sel], layers, sub, k0)
    err = float(np.max(np.abs(o[sel, 0] + 1j * o[sel, 1] - ref[:, 0]) + np.abs(o[sel, 2] + 1j * o[sel, 3] - ref[:, 1])))
    print(f"K2 stack {n} orders x {len(layers)} layers: triton {t*1e3:.3f} ms, err {err:.1e}")
    rows.append(("stack", n, "triton", t, err))
    # K3
    for N in (1024, 2048):
        A = torch.randn(N, N, dtype=torch.complex128, device=dev); B = torch.randn(N, N, dtype=torch.complex128, device=dev)
        Ar, Ai, Br, Bi = A.real.contiguous(), A.imag.contiguous(), B.real.contiguous(), B.imag.contiguous()
        Cr = torch.empty_like(Ar); Ci = torch.empty_like(Ar)
        grid = (triton.cdiv(N, 64), triton.cdiv(N, 64))
        try:
            run = lambda: zgemm_kernel[grid](Ar, Ai, Br, Bi, Cr, Ci, N, BM=64, BN=64, BK=16)
            t = tm(run, 3)
            ref = A @ B
            err = float(torch.max(torch.abs(torch.complex(Cr, Ci) - ref)) / torch.max(torch.abs(ref)))
        except Exception as ex:
            t, err = float("nan"), float("nan"); print("K3 triton failed:", str(ex)[:300])
        tt = tm(lambda: A @ B, 3)
        print(f"K3 zgemm N={N}: triton 4xdot {t*1e3:.1f} ms ({8*N**3/t/1e9:.0f} GF/s, err {err:.1e}), torch/cuBLAS {tt*1e3:.1f} ms ({8*N**3/tt/1e9:.0f} GF/s)")
        rows.append(("zgemm", N, "triton", t, err)); rows.append(("zgemm", N, "cublas_native", tt, 0.0))
    os.makedirs(os.path.join(HERE, "..", "timing"), exist_ok=True)
    with open(os.path.join(HERE, "..", "timing", "backend_triton.csv"), "w") as f:
        f.write(f"# {gpu} triton {triton.__version__} torch {torch.__version__}\nkernel,size,impl,seconds,err\n")
        for r in rows:
            f.write(",".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
