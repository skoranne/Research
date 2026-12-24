#!/usr/bin/env python3
"""One layout file per chip with everything in it:   python3 write_oasis.py epic|tpu4      -> out/<name>_assembled.oas and .gds
Photonic chip as drawn; every SKY130 die mirrored (face down) at its place. The die layers keep their SKY130 numbers + 1000, so they stay apart from the photonic kit's."""
import json, os, sys
import gdstk
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"); N = sys.argv[1]; ch = json.load(open(os.path.join(OUT, N + "_chip.json"))); lib = gdstk.read_gds(os.path.join(OUT, N + "_pic.gds"))
top = lib.new_cell(N + "_assembled"); pic = [c for c in lib.top_level() if c is not top][0]; top.add(gdstk.Reference(pic)); done = {}; names = {c.name for c in lib.cells}
for d in ch["dies"]:
    if d["gds"] not in done:
        l2 = gdstk.read_gds(os.path.join(OUT, d["gds"])); t = next(c for c in l2.cells if c.name == d["top"])
        for c in l2.cells:
            for s in list(c.polygons) + list(c.paths): 
                if isinstance(s, gdstk.Polygon): s.layer += 1000
                else: s.set_layers(*[x + 1000 for x in s.layers])
            for s in c.labels: s.layer += 1000
            c.name = (c.name if c.name not in names else d["name"] + "_" + c.name)
        names |= {c.name for c in l2.cells}; lib.add(*l2.cells); done[d["gds"]] = t
    top.add(gdstk.Reference(done[d["gds"]], tuple(d["at"]), rotation=3.141592653589793, x_reflection=True))
lib.write_gds(os.path.join(OUT, N + "_assembled.gds")); lib.write_oas(os.path.join(OUT, N + "_assembled.oas"), compression_level=6)
print(N, "assembled:", {f: round(os.path.getsize(os.path.join(OUT, f"{N}_assembled.{f}")) / 1e6, 1) for f in ("gds", "oas")}, "MB,", len(ch["dies"]), "dies")
