"""Download compact official UT Austin / IEEE EMCC RCS Benchmark golden datasets & NASA Almond mesh
from https://github.com/UTAustinCEMGroup/AustinCEMBenchmarks into em_solvers/benchmarks/austin_rcs/."""
import json
import os
import urllib.parse
import urllib.request
import zipfile

OUTDIR = os.path.dirname(os.path.abspath(__file__)) + "/austin_rcs"
os.makedirs(OUTDIR, exist_ok=True)

api_url = "https://api.github.com/repos/UTAustinCEMGroup/AustinCEMBenchmarks/git/trees/HEAD?recursive=1"
req = urllib.request.Request(api_url, headers={"User-Agent": "MetaFD-EM-Benchmark"})
with urllib.request.urlopen(req, timeout=20) as resp:
    tree = json.load(resp).get("tree", [])

almond_blobs = [it for it in tree if it.get("type") == "blob" and "Problem III-Almonds" in it["path"]]
print("Problem III-Almonds files in AustinCEMBenchmarks:")
for it in sorted(almond_blobs, key=lambda x: x.get("size", 0)):
    print(f"  {it.get('size', 0):10d}  {it['path']}")

# Select compact (< 3 MB) essential files: IIIA PEC Almond Reference Data, ProblemDescription PDF,
# smallest UNV/INP surface mesh of the PEC Almond, plus IA PEC Sphere & IIA PEC Plate Reference Data!
wanted = []
for it in tree:
    if it.get("type") != "blob":
        continue
    p = it["path"]
    sz = it.get("size", 0)
    if p.endswith("IIIA-Reference Data.zip") or p.endswith("IIIA-ProblemDescription.pdf"):
        wanted.append((p, sz))
    elif p.endswith("IA-Reference Data.zip") or p.endswith("IIA-Reference Data.zip"):
        wanted.append((p, sz))
    elif "Problem III-Almonds" in p and ("INP_Meshes" in p or "UNV_Meshes" in p or "Models" in p) and sz < 3_000_000:
        wanted.append((p, sz))

# Keep at most the 2 smallest Almond meshes
meshes = sorted([w for w in wanted if "Meshes" in w[0] or "Models" in w[0]], key=lambda x: x[1])[:2]
non_meshes = [w for w in wanted if not ("Meshes" in w[0] or "Models" in w[0])]
selected = non_meshes + meshes

base_raw = "https://raw.githubusercontent.com/UTAustinCEMGroup/AustinCEMBenchmarks/HEAD/"
print("\nDownloading selected official golden benchmarks:")
for path, sz in selected:
    url = base_raw + urllib.parse.quote(path)
    fname = os.path.basename(path).replace(" ", "_")
    dst = os.path.join(OUTDIR, fname)
    print(f"  -> {fname} ({sz/1024:.1f} KB)")
    urllib.request.urlretrieve(url, dst)
    if dst.endswith(".zip"):
        sub = os.path.join(OUTDIR, fname[:-4])
        os.makedirs(sub, exist_ok=True)
        with zipfile.ZipFile(dst, "r") as zf:
            zf.extractall(sub)
        print(f"     extracted {len(os.listdir(sub))} entries to {fname[:-4]}/")
print("Done!")
