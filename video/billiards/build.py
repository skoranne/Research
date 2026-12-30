"""Assemble rendered sessions: even loudness, subtitles, chapters, transcript, one full film."""
import glob, json, os, re, subprocess, sys
OUT = os.environ.get("OUT", "final"); os.makedirs(OUT, exist_ok=True); TMP = ".cache/join"; os.makedirs(TMP, exist_ok=True)
ff = lambda *a: subprocess.run(["ffmpeg", "-v", "error", "-y", *a], check=True)
def dur(f): return float(subprocess.check_output(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", f]))
def ts(t): t = max(t, 0); return "%02d:%02d:%06.3f" % (t//3600, t//60 % 60, t % 60)
def chunks(text, n=84):
    out = []
    for s in re.split(r"(?<=[.?!:]) ", text):
        while len(s) > n:
            c = max([m.end() for m in re.finditer(r"[,;] ", s[:n]) if m.end() > n*.4] or [s.rfind(" ", 0, n)+1]); out.append(s[:c].strip()); s = s[c:]
        if out and len(out[-1])+len(s) < 40 and out[-1][-1] in ".?!": out[-1] += " "+s
        elif s: out.append(s)
    return out
def wrap(s):
    if len(s) <= 44: return s
    m = min((i for i, c in enumerate(s) if c == " "), key=lambda i: abs(i-len(s)/2)); return s[:m]+"\n"+s[m+1:]
def srt(caps, off=0, k0=1):
    L = []
    for t, d, x in caps:
        c = chunks(x); n = sum(map(len, c)); a = t+off
        for s in c:
            b = a+d*len(s)/n; L.append("%d\n%s --> %s\n%s\n" % (k0+len(L), ts(a).replace(".", ","), ts(b-.02).replace(".", ","), wrap(s))); a = b
    return L
names, off, full, meta, md = [], 0, [], [";FFMETADATA1"], ["# Narration script\n"]
N_ = sorted(i for i in (int(re.findall(r"s(\d+)\.json", f)[0]) for f in glob.glob("talk/meta/s*.json")) if i > 0)      # part 0 is the pipeline test
for i in N_:
    n = "%02d" % i; v = glob.glob(f".cache/media_full_{n}/videos/s{n}/*/S{n}.mp4")[0]; m = json.load(open(f"talk/meta/s{n}.json"))
    slug = re.sub(r"[^a-z0-9]+", "_", m["title"].lower()).strip("_"); o = f"{OUT}/part_{n}_{slug}.mp4"
    s = srt(m["caps"]); open(o[:-4]+".srt", "w").write("\n".join(s))
    # one unbroken sound track, exactly as long as the picture (holes make some players drift)
    nf = int(subprocess.check_output(["ffprobe", "-v", "error", "-count_packets", "-select_streams", "v", "-show_entries", "stream=nb_read_packets", "-of", "csv=p=0", v])); N = nf*1600
    e = subprocess.run(["ffmpeg", "-hide_banner", "-nostats", "-i", v, "-vn", "-af", "ebur128", "-f", "null", "-"], capture_output=True, text=True).stderr
    g = -16-float(re.findall(r"I:\s+(-?[\d.]+) LUFS", e)[-1]); wav = f"{TMP}/a{n}.wav"; vid = f"{TMP}/v{n}.mp4"
    ff("-i", v, "-vn", "-af", f"volume={g:.2f}dB,aresample=192000,alimiter=limit=0.8:level=0:latency=1:attack=2:release=60,aresample=48000,apad=whole_len={N},atrim=end_sample={N}", "-c:a", "pcm_s16le", wav)
    ff("-i", v, "-map", "0:v", "-c", "copy", "-video_track_timescale", "15360", vid)
    ff("-i", vid, "-i", wav, "-i", o[:-4]+".srt", "-map", "0:v", "-map", "1:a", "-map", "2", "-c:v", "copy", "-c:a", "aac", "-b:a", "160k", "-c:s", "mov_text", "-metadata:s:s:0", "language=eng", "-metadata", "title=Sinai billiard device key, part %d: %s" % (i, m["title"]), "-movflags", "+faststart", o)
    d = dur(o); names.append(o); full += srt(m["caps"], off, len(full)+1)
    md.append("\n## Part %d: %s (starts at %s)\n" % (i, m["title"], ts(off)[:8])); ch = m["chap"]
    for j, (t, c) in enumerate(ch):
        e = ch[j+1][0] if j+1 < len(ch) else d; c = c.replace("``", '"').replace("''", '"')
        meta += ["[CHAPTER]", "TIMEBASE=1/1000", "START=%d" % ((off+(0 if j == 0 else t))*1000), "END=%d" % ((off+e)*1000), "title=%d. %s" % (i, c)]
        md.append("\n### %s  [%s]\n" % (c, ts(t)[3:8])); md += [x+"\n" for a, _, x in m["caps"] if (t if j else 0)-.01 <= a < e]
    off += d; print(o, "%.1f s" % d, "%.1f MB" % (os.path.getsize(o)/1e6))
open(f"{OUT}/narration_script.md", "w").write("\n".join(md)); open(f"{OUT}/billiards_full.srt", "w").write("\n".join(full))
open(".cache/meta.txt", "w").write("\n".join(meta)); 
for k, e in (("a", "wav"), ("v", "mp4")): open(f"{TMP}/{k}.txt", "w").write("".join("file '%s'\n" % os.path.abspath(f"{TMP}/{k}{i:02d}.{e}") for i in N_))
ff("-f", "concat", "-safe", "0", "-i", f"{TMP}/a.txt", "-c:a", "pcm_s16le", f"{TMP}/full.wav")
ff("-f", "concat", "-safe", "0", "-i", f"{TMP}/v.txt", "-i", f"{TMP}/full.wav", "-i", f"{OUT}/billiards_full.srt", "-i", ".cache/meta.txt", "-map", "0:v", "-map", "1:a", "-map", "2", "-map_metadata", "3", "-map_chapters", "3", "-c:v", "copy", "-c:a", "aac", "-b:a", "160k", "-c:s", "mov_text", "-metadata", "title=A Sinai billiard on a chip: from chaotic rays to a photonic device key", "-movflags", "+faststart", f"{OUT}/billiards_full.mp4")
print("full", "%.1f min" % (dur(f"{OUT}/billiards_full.mp4")/60), "%.1f MB" % (os.path.getsize(f"{OUT}/billiards_full.mp4")/1e6))
