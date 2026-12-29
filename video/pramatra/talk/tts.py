"""Make one voice clip per beat, for every beat text in s*.py that has none yet."""
import ast, glob, hashlib, os, re, sys, soundfile as sf
from kokoro_onnx import Kokoro
HERE = os.path.dirname(os.path.abspath(__file__)); MODEL = os.environ.get("KOKORO", os.path.join(HERE, "../.cache/tts"))
VOICE = os.environ.get("VOICE", "af_heart")
SAY = {}   # caption spelling -> spelling the voice pronounces correctly
p = os.path.join(HERE, "say.txt")
if os.path.exists(p): SAY = dict(l.rstrip("\n").split("=", 1) for l in open(p) if "=" in l)
def spoken(t): return re.sub(r"\s+", " ", t.replace("|", " ")).strip()
def voiced(t):
    for a, b in SAY.items(): t = re.sub(r"\b%s\b" % re.escape(a), b, t)
    return t
todo = []
ONLY = sys.argv[1:]
for f in sorted(glob.glob(os.path.join(HERE, "s[01]*.py"))):
    if ONLY and os.path.basename(f)[1:3] not in ONLY: continue
    for n in ast.walk(ast.parse(open(f).read())):
        if isinstance(n, ast.Call) and getattr(n.func, "attr", "") in ("beat", "opening", "closing"):
            t = spoken(ast.literal_eval(n.args[0])); o = os.path.join(HERE, "voice", hashlib.sha1(t.encode()).hexdigest()[:16]+".wav")
            if not os.path.exists(o): todo.append((o, t))
print(len(todo), "clips to make"); k = Kokoro(MODEL+"/kokoro-v1.0.onnx", MODEL+"/voices-v1.0.bin") if todo else None
tot = 0
for o, t in todo:
    a, sr = k.create(voiced(t), voice=VOICE, speed=1.0, lang="en-us"); sf.write(o+".tmp.wav", a, sr, subtype="PCM_16"); os.replace(o+".tmp.wav", o); tot += len(a)/sr
print("%.1f min of audio" % (tot/60))
