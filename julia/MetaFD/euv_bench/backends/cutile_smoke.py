import cupy as cp, numpy as np, cuda.tile as ct
TILE = 256
@ct.kernel
def vadd(a, b, c):
    i = ct.bid(0)
    x = ct.load(a, index=(i,), shape=(TILE,))
    y = ct.load(b, index=(i,), shape=(TILE,))
    ct.store(c, index=(i,), tile=ct.sqrt(x * x + y))
n = 1 << 20
a = cp.random.rand(n); b = cp.random.rand(n); c = cp.empty_like(a)
ct.launch(cp.cuda.get_current_stream(), (n // TILE, 1, 1), vadd, (a, b, c))
cp.cuda.Device().synchronize()
print("cuTile float64 ok, max err", float(cp.max(cp.abs(c - cp.sqrt(a * a + b)))))
