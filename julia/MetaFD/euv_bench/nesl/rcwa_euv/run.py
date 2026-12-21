#!/usr/bin/env python3
"""run.py -- run the rcwa_euv VCODE programs on vx-cpp and check them against expected/ (gen_ref.jl).

  ./run.py [--rt cpu,gpu-int8,gpu-fp64,gpu-strict] [--kernels rmm,zmul4] [--sizes 162,450] [--maxn-cpu 1058]
           [--vx OTHER/vx-cpp --label @branch]

Runtimes (vx-cpp flags; every run adds --emit-stats and VX_GEMMDBG=1, whose stderr shows whether
the GEMM path was taken):
  cpu         --backend=cpu --threads=8
  gpu-strict  --backend=gpu                       (vx-cpp default: --fp=strict, which never emulates)
  gpu-fp64    --backend=gpu --fp=fast --gemm=fp64  (native FP64 GEMM tile)
  gpu-int8    --backend=gpu --fp=fast --gemm=int8  (FP64 emulated with INT8 tensor cores, Ozaki II)
GPU runs go through flock /tmp/metafd_gpu.lock + MetaFD guard.sh 25 + timeout 1500 (shared GB10).
Each run: results/raw/<host>_<kernel>_<n>_<b>_<rt>.txt (stdout+stderr); one line per run is appended
to results/runs_<host>.csv.  The printed table has: GEMM launches by kind (jit = native JIT tile,
emu = Ozaki INT8, tile = probe+tile kernel), recogniser rejects, kernel counts, times, GF/s and the
relative error of the checksums against Julia (max |d checksum| / sum |entries|).
"""
import argparse, csv, os, re, socket, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.abspath(os.path.join(HERE, "..", ".."))
VX = os.path.join(R, "build", os.uname().machine, "vx-cpp")
GUARD = os.environ.get("GUARD", "/scratch1/skoranne/RESEARCH_MM/Research/julia/MetaFD/scripts/guard.sh")
HOST = socket.gethostname().split(".")[0]
RTS = {
    "cpu": ["--backend=cpu", "--threads=8"],
    "gpu-strict": ["--backend=gpu"],
    "gpu-fp64": ["--backend=gpu", "--fp=fast", "--gemm=fp64"],
    "gpu-int8": ["--backend=gpu", "--fp=fast", "--gemm=int8"],
}
D = os.path.join(HERE, "data")


def setup(kernel, n, b):
    with open(os.path.join(D, "cur_i.txt"), "w") as f:
        f.write(f"( {n} {b} )\n")
    def link(src, dst):
        p = os.path.join(D, dst)
        if os.path.lexists(p):
            os.remove(p)
        os.symlink(src, p)
    if kernel == "slabfile":
        for x in ("m", "p", "q", "psi", "f"):
            link(f"slab_{n}_{x}.txt", f"cur_{x}.txt")
    elif kernel == "slab":
        link(f"syn_{n}_f.txt", "cur_f.txt")


def nums(s):
    i, j = s.rfind("("), s.rfind(")")
    return [float(t) for t in s[i + 1:j].split()]


def relerr(kernel, got, ref):
    if kernel == "stack":
        return max(abs(g - r) / max(abs(r), 1.0) for g, r in zip(got[:4], ref[:4]))
    blocks = [(0, 5), (5, 10)] if kernel in ("star", "slab", "slabfile") else [(0, 5)]
    e = 0.0
    for a, z in blocks:
        den = ref[z - 1]
        e = max(e, max(abs(got[i] - ref[i]) for i in range(a, z - 1)) / den)
    return e


def run(kernel, n, b, rt, timeout=1500, vx=VX, label=""):
    setup(kernel, n, b)
    vc = os.path.join(HERE, "vc", f"{kernel}.vc")
    cmd = [vx] + RTS[rt] + ["--emit-stats", vc]
    if rt.startswith("gpu"):
        cmd = ["flock", "/tmp/metafd_gpu.lock", GUARD, "25", "timeout", str(timeout)] + cmd
    else:
        cmd = [GUARD, "25", "timeout", str(timeout)] + cmd
    env = dict(os.environ, VX_GEMMDBG="1")
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    wall = time.time() - t0
    raw = os.path.join(HERE, "results", "raw")
    os.makedirs(raw, exist_ok=True)
    with open(os.path.join(raw, f"{HOST}_{kernel}_{n}_{b}_{rt}{label}.txt"), "w") as f:
        f.write(" ".join(cmd) + "\n" + p.stdout + "\n--- stderr\n" + p.stderr)
    err = p.stderr
    row = dict(kernel=kernel, n=n, b=b, rt=rt + label, rc=p.returncode, wall=round(wall, 2))
    row["jit"] = len(re.findall(r"^GEMMJIT ", err, re.M))
    row["emu"] = len(re.findall(r"^GEMM-EMU ", err, re.M))
    row["tile"] = len(re.findall(r"^GEMM \d", err, re.M))
    rej = re.findall(r"^GEMM reject at (\w+)", err, re.M)
    row["reject"] = ",".join(f"{k}:{rej.count(k)}" for k in sorted(set(rej))) or "-"
    m = re.search(r'\{"backend".*\}', err)
    st = {}
    if m:
        import json
        st = json.loads(m.group(0))
    row["kern_dev"] = st.get("kernels_device", "")
    row["kern_host"] = st.get("kernels_host", "")
    row["fused"] = st.get("fused_kernels", "")
    row["loopjit"] = st.get("loopjit", "")
    exp = os.path.join(HERE, "expected", f"{kernel}_{n}_{b}.txt")
    try:
        v = nums(p.stdout)
        tw, tr = v[0], v[1]
        ref = [float(x) for x in open(exp).readline().split()]
        fl, ref = ref[0], ref[1:]
        row.update(tw=tw, tr=tr, gfs=round(fl / tr / 1e9, 2) if fl else "",
                   relerr=f"{relerr(kernel, v[3:], ref):.1e}")
        if kernel in ("star", "slab", "slabfile"):
            row["sk"] = "/".join(str(int(x)) for x in v[13:])
    except Exception as e:  # noqa: BLE001
        row.update(tw="", tr="", gfs="", relerr=f"FAIL({p.returncode}: {str(e)[:40]})")
    return row


COLS = ["kernel", "n", "b", "rt", "rc", "tw", "tr", "gfs", "relerr", "jit", "emu", "tile", "reject",
        "kern_dev", "kern_host", "fused", "loopjit", "wall", "sk"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rt", default="cpu,gpu-strict,gpu-fp64,gpu-int8")
    ap.add_argument("--kernels", default="")
    ap.add_argument("--sizes", default="")
    ap.add_argument("--maxn-cpu", type=int, default=1058)
    ap.add_argument("--vx", default=VX, help="vx-cpp binary (default: this checkout's build)")
    ap.add_argument("--label", default="", help="suffix for the runtime column, e.g. @rcwa-gemm")
    a = ap.parse_args()
    cases = [l.split() for l in open(os.path.join(HERE, "cases.txt")) if l.strip() and not l.startswith("#")]
    ks = a.kernels.split(",") if a.kernels else None
    ns = [int(x) for x in a.sizes.split(",")] if a.sizes else None
    out = os.path.join(HERE, "results", f"runs_{HOST}.csv")
    new = not os.path.exists(out)
    with open(out, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS + ["date"], extrasaction="ignore")
        if new:
            w.writeheader()
        print(" ".join(f"{c:>8}" for c in COLS), flush=True)
        for k, n, b in cases:
            n, b = int(n), int(b)
            if (ks and k not in ks) or (ns and n not in ns):
                continue
            for rt in a.rt.split(","):
                if rt == "cpu" and k != "stack" and n > a.maxn_cpu:
                    continue
                row = run(k, n, b, rt, vx=a.vx, label=a.label)
                row["date"] = time.strftime("%Y-%m-%d %H:%M")
                w.writerow(row)
                f.flush()
                print(" ".join(f"{str(row.get(c, '')):>8}" for c in COLS), flush=True)


if __name__ == "__main__":
    main()
