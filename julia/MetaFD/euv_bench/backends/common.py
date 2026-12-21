"""Shared NumPy helpers for the backend kernel benchmarks (same formulas as src/rcwa.jl)."""
import numpy as np


def orders_rect(M):
    G = [(m, n) for m in range(-M, M + 1) for n in range(-M, M + 1)]
    G.sort(key=lambda g: (g[0] ** 2 + g[1] ** 2, g[0], g[1]))
    return np.array(G, dtype=np.int32)


def stack_ref(kr2, layers, sub, w):
    out = np.zeros((len(kr2), 2), complex)
    for t, k in enumerate(kr2):
        def kz(e):
            q = np.sqrt(complex(e * w * w - k))
            return -q if q.imag < 0 else q
        q = kz(sub); ys = w / q; yp = q / (sub * w)
        for e, d in reversed(layers):
            q = kz(e); zs = w / q; zp = q / (e * w); ph = np.exp(2j * q * d)
            rs = (zs - ys) / (zs + ys) * ph; rp = (zp - yp) / (zp + yp) * ph
            ys = zs * (1 - rs) / (1 + rs); yp = zp * (1 - rp) / (1 + rp)
        out[t] = (ys, yp)
    return out
