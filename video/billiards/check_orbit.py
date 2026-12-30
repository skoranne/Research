"""The ray tracer of talk/common.py against orbits of the paper's Julia code (data/billiards_orbit_*.dat): start at the first point, aim at the second, compare the following collisions.
Chaos multiplies a rounding error by about 6 per visit to the disc, so only the first collisions can agree.   python check_orbit.py   (from this folder, with the Manim environment)"""
import math, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "talk"))
from common import trace
ok = True
for name, r in (("ours", 0.76), ("poster", 0.4), ("free", 0.4)):
    P = [tuple(map(float, l.split())) for l in open("data/billiards_orbit_%s.dat" % name) if l[0] not in "#%" and l.strip()]
    th = math.atan2(P[1][1]-P[0][1], P[1][0]-P[0][0]); Q = trace(P[0][0], P[0][1], th, len(P)-1, r)
    d = [math.hypot(q[0]-p[0], q[1]-p[1]) for p, q in zip(P, Q)]; n = next((i for i, v in enumerate(d) if v > 1e-6), len(d))
    print("%-7s r = %.2f: %d points; the first %d agree to 1e-6 (largest difference among the first 8: %.1e)" % (name, r, len(P), n, max(d[:8]))); ok &= n >= 8
sys.exit(0 if ok else 1)
