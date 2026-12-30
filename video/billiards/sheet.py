"""contact sheet: the last frame of every beat.  sheet.py NN [quality] [mid]"""
import json, subprocess, sys, os, glob
n = sys.argv[1]; d = sys.argv[2] if len(sys.argv) > 2 else "draft"
v = glob.glob(f".cache/media_{d}_{n}/videos/s{n}/*/S{n}.mp4")[0]; m = json.load(open(f"talk/meta/s{n}.json"))
os.makedirs("sheets", exist_ok=True); os.makedirs(".cache/fr", exist_ok=True)
fs = []
ts = [c[0]+c[1]-.05 for c in m["caps"]]
if "mid" in sys.argv: ts = [c[0]+c[1]*.5 for c in m["caps"]]
for i, t in enumerate(ts):
    f = f".cache/fr/{n}_{i:02d}.png"; subprocess.run(["ffmpeg", "-v", "error", "-y", "-ss", f"{t:.2f}", "-i", v, "-frames:v", "1", "-vf", "scale=640:-1,drawbox=w=iw:h=ih:color=gray", f]); fs.append(f)
from PIL import Image
for k in range(0, len(fs), 12):
    g = [Image.open(f).convert("RGB") for f in fs[k:k+12]]; w, h = g[0].size
    S = Image.new("RGB", (3*w, ((len(g)+2)//3)*h))
    for i, im in enumerate(g): S.paste(im, (i % 3*w, i//3*h))
    S.save(f"sheets/s{n}_{k//12}{"m" if "mid" in sys.argv else ""}.png"); print(f"sheets/s{n}_{k//12}{"m" if "mid" in sys.argv else ""}.png", len(g))
