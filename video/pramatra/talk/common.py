"""Shared look, narration timing and drawing helpers for the PRAMATRA video (framework from the earlier seminar video).

A scene calls self.beat("spoken text | more text", anim0, anim1).  Each "|" marks
where the next animation starts.  The voice clip is looked up by the text's hash in
voice/ (made by tts.py); replace a clip with your own recording of any length and
the animation re-times itself on the next render.
"""
from manim import *
import hashlib, json, math, os, re, wave
HERE = os.path.dirname(os.path.abspath(__file__))
BG, PANEL = "#0E1525", "#1B2740"
INK, MUTED = "#E8ECF4", "#93A0B8"
GOLD, BLUE_, CORAL, TEAL, VIO, LIME = "#F2B84B", "#6FA8FF", "#F0776C", "#4FC1B5", "#B493F0", "#A8D66B"
PAL = [GOLD, BLUE_, CORAL, TEAL, VIO, LIME, "#F29BC3", "#59D0F0", "#D8A07A", "#E5E27A", "#8FA2FF", "#C9CEDA", "#6FD08C"]
config.background_color = BG
tt = TexTemplate(documentclass=r"\documentclass{article}")  # plain article: needs no standalone.cls
tt.add_to_preamble(r"\usepackage{amsmath,amssymb}\usepackage{lmodern}\pagestyle{empty}\setlength{\textwidth}{60cm}\renewcommand{\familydefault}{\sfdefault}"
                   r"\newcommand{\Z}{\mathbb{Z}}\newcommand{\F}{\mathbb{F}}\newcommand{\Q}{\mathbb{Q}}\newcommand{\Cay}{\mathrm{Cay}}\newcommand{\Aut}{\mathrm{Aut}}")
config.tex_template = tt

def T(s, size=34, color=INK, w=None, **k):
    if w: s = r"\begin{minipage}{%.2fcm}\raggedright %s\end{minipage}" % (w/(.029*size), s)   # w in frame units
    return Tex(s, font_size=size, color=color, **k)
def M(*s, size=40, color=INK, **k): return MathTex(*s, font_size=size, color=color, **k)
def col(*m, buff=.35, edge=LEFT): return VGroup(*m).arrange(DOWN, buff=buff, aligned_edge=edge)
def row(*m, buff=.5): return VGroup(*m).arrange(RIGHT, buff=buff)
def box(m, color=GOLD, buff=.25, fill=PANEL):
    return VGroup(RoundedRectangle(corner_radius=.12, width=m.width+2*buff, height=m.height+2*buff, stroke_color=color,
                  stroke_width=2.5, fill_color=fill, fill_opacity=1).move_to(m), m)
def card(head, body, w=6.0, color=GOLD, hs=30, bs=30):
    """boxed statement: small coloured heading over a wrapped body (w in frame units)"""
    b = T(body, bs, w=w); h = T(r"\textbf{%s}" % head, hs, color)
    return box(col(h, b, buff=.22), color)

class RT:
    """an animation (or list) with its own run time"""
    def __init__(s, rt, *a): s.rt, s.a = rt, a

def spoken(text): return re.sub(r"\s+", " ", text.replace("|", " ")).strip()
def key(text): return hashlib.sha1(spoken(text).encode()).hexdigest()[:16]
def clip(text):
    f = os.path.join(HERE, "voice", key(text)+".wav")
    if os.path.exists(f):
        with wave.open(f) as w: return f, w.getnframes()/w.getframerate()
    return None, len(text.split())/2.7

class Net(VGroup):
    """a graph: pos maps vertex -> point, E is a list of pairs"""
    def __init__(s, pos, E, names=None, r=.2, fs=22, edge=MUTED, ew=2, eo=.75, label=True):
        super().__init__()
        s.V = list(pos); s.E = {frozenset(e): Line(pos[e[0]], pos[e[1]], color=edge, stroke_width=ew, stroke_opacity=eo) for e in E}
        s.N = {}
        for v in s.V:
            c = Circle(r, stroke_color=INK, stroke_width=1.6, fill_color=PANEL, fill_opacity=1).move_to(pos[v]); c.isdot = True
            g = VGroup(c)
            if label: g.add(MathTex(str((names or {}).get(v, v)), font_size=fs, color=INK).move_to(pos[v]))
            s.N[v] = g
        s.edges = VGroup(*s.E.values()); s.nodes = VGroup(*s.N.values()); s.add(s.edges, s.nodes)
    def fill(s, v, c):
        n = s.N[v]; a = [n[0].animate.set_fill(c, 1)]
        if len(n) > 1: a.append(n[1].animate.set_color(BG if c != PANEL else INK))
        return a
    def paint(s, cells, cols=PAL): return [a for i, c in enumerate(cells) for v in c for a in s.fill(v, cols[i % len(cols)])]
    def paintnow(s, cells, cols=PAL):
        for i, c in enumerate(cells):
            for v in c:
                s.N[v][0].set_fill(cols[i % len(cols)], 1)
                if len(s.N[v]) > 1: s.N[v][1].set_color(BG)
        return s
    def plain(s): return s.paint([s.V], [PANEL])
    def hot(s, es, c=GOLD, w=4): return [s.E[frozenset(e)].animate.set_stroke(c, w, 1) for e in es]
    def cool(s, es=None): return [e.animate.set_stroke(MUTED, 2, .75) for k, e in s.E.items() if es is None or k in map(frozenset, es)]
    def at(s, v): return s.N[v][0].get_center()

def ring(p, R, c=ORIGIN): return {x: np.array(c)+R*np.array([math.sin(2*PI*x/p), math.cos(2*PI*x/p), 0]) for x in range(p)}
class Circ(Net):
    """Cay(Z_p, S) drawn on a clock face, 0 at the top"""
    def __init__(s, p, S, R=2.3, c=ORIGIN, **k):
        s.p, s.S = p, sorted({a % p for a in S} | {-a % p for a in S})
        super().__init__(ring(p, R, c), sorted({tuple(sorted((x, (x+a) % p))) for x in range(p) for a in s.S}), **k)

def refine(N, c):
    """every pass of colour refinement, as lists of cells"""
    out = []
    while True:
        d = {}
        for i, v in enumerate(c): d.setdefault(v, []).append(i)
        cells = [d[k] for k in sorted(d)]
        if out and len(cells) == len(out[-1]): return out
        out.append(cells)
        k = [(c[x], tuple(sorted(c[y] for y in N[x]))) for x in range(len(N))]
        r = {v: i for i, v in enumerate(sorted(set(k)))}; c = [r[v] for v in k]
def nbrs(p, S): return [[(x+a) % p for a in S] for x in range(p)]

def clock(p=13, S=(), R=2.55, c=LEFT*3.6+DOWN*.25, **k):
    n = Circ(p, S, R, c, **{**dict(r=.25, fs=26), **k}); n.pos = ring(p, R, c); return n
def move(n, f, arc=.6):
    """vertex x travels to the place of f(x)"""
    return [n.N[x].animate(path_arc=arc).move_to(n.pos[f(x) % n.p]) for x in n.V]
def side(*m, x=.35, y=2.6, buff=.38):
    return VGroup(*m).arrange(DOWN, buff=buff, aligned_edge=LEFT).move_to([x, y, 0], UL)
def thm(name, body, w=12.2, color=GOLD, bs=34): return card(name, body, w, color, 32, bs)

class Talk(Scene):
    num, title, sub = 0, "", ""
    def setup(self): self.caps, self.chap, self.hdr, self.log = [], [], None, []
    @property
    def now(self): return self.renderer.time
    def hold(self, t):
        if t > 1/config.frame_rate: self.wait(t)
    def _anims(self, a):
        if isinstance(a, (list, tuple)): return [y for x in a for y in self._anims(x)]
        if isinstance(a, Mobject): return [FadeIn(a, shift=UP*.12)]
        return [a]
    def beat(self, text, *anims, tail=.4, rt=1.3):
        segs = text.split("|"); assert len(anims) <= len(segs), (len(anims), len(segs), text)
        f, dur = clip(text); t0 = self.now
        if f: self.add_sound(f)
        n = [len(s.strip())+1 for s in segs]; st = [dur*sum(n[:i])/sum(n) for i in range(len(n)+1)]
        for i, a in enumerate(anims):
            self.hold(t0+st[i]-self.now)
            if a is None: continue
            slot = max(t0+st[i+1]-self.now, .4); r = rt
            if isinstance(a, RT): r, a = a.rt, list(a.a)
            self.play(*self._anims(a), run_time=min(r, slot))
        self.hold(t0+dur+tail-self.now)
        self.caps.append((t0, dur, spoken(text))); self.audit()
    def wipe(self, *keep, rt=.6):
        k = set(keep) | ({self.hdr} if self.hdr else set())
        g = [m for m in self.mobjects if m not in k]
        if g: self.play(*[FadeOut(m) for m in g], run_time=rt)
    def sec(self, t):
        """clear the stage and start a titled part"""
        self.wipe(); self.chap.append((self.now, t))
        h = VGroup(T(r"\textbf{Part %d}" % self.num, 24, GOLD), T(t, 24, MUTED)).arrange(RIGHT, buff=.3).to_corner(UL, buff=.35)
        a = [FadeIn(h)] + ([FadeOut(self.hdr)] if self.hdr else [])
        self.play(*a, run_time=.4); self.hdr = h
    def opening(self, text):
        a = T(r"\textbf{Part %d}" % self.num, 36, GOLD); b = T(r"\textbf{%s}" % self.title, 58); c = T(self.sub, 32, MUTED)
        l = Line(LEFT*4, RIGHT*4, color=GOLD, stroke_width=3)
        g = VGroup(a, b, l, c).arrange(DOWN, buff=.4); self.chap.append((self.now, self.title))
        if b.width > 13: b.scale_to_fit_width(13)
        self.beat(text, [FadeIn(a), Write(b), Create(l), FadeIn(c)], rt=2)
    def closing(self, text, *pts):
        """take-home points, one per '|' segment"""
        self.sec("What to remember")
        g = col(*[VGroup(Dot(color=GOLD), T(p, 36, w=11)).arrange(RIGHT, buff=.3, aligned_edge=UP) for p in pts], buff=.5).move_to(DOWN*.1)
        self.beat(text, *list(g)); self.wipe(rt=.8); 
        if self.hdr: self.play(FadeOut(self.hdr), run_time=.3); self.hdr = None
        self.wait(.4)
    def audit(self):
        it = []
        def walk(m):
            if isinstance(m, SingleStringMathTex):
                f = m.family_members_with_points()
                if f and max(f[0].get_fill_opacity(), f[-1].get_fill_opacity()) > .05: it.append((m.tex_string[:40], m))
                return
            if getattr(m, "isdot", False): it.append(("dot", m)); return
            for x in m.submobjects: walk(x)
        for m in self.mobjects: walk(m)
        B = [(n, m.get_left()[0], m.get_right()[0], m.get_bottom()[1], m.get_top()[1], id(m)) for n, m in it]
        for i, a in enumerate(B):
            if a[1] < -6.98 or a[2] > 6.98 or a[3] < -3.95 or a[4] > 3.95: self.log.append("%.1fs OUT %s" % (self.now, a[0]))
            for b in B[i+1:]:
                if a[0] == b[0] == "dot" : continue
                w, h = min(a[2], b[2])-max(a[1], b[1]), min(a[4], b[4])-max(a[3], b[3])
                if w > .03 and h > .03 and "dot" not in (a[0], b[0]): self.log.append("%.1fs OVER %s <> %s" % (self.now, a[0], b[0]))
                elif w > .03 and h > .03:
                    t, d = (a, b) if b[0] == "dot" else (b, a)
                    if not (d[1]-.02 <= t[1] and t[2] <= d[2]+.02): self.log.append("%.1fs DOT %s" % (self.now, t[0]))
    def tear_down(self):
        json.dump(dict(num=self.num, title=self.title, dur=self.now, caps=self.caps, chap=self.chap),
                  open(os.path.join(HERE, "meta", "s%02d.json" % self.num), "w"))
        print("AUDIT", self.num, "%.1fs" % self.now, *sorted(set(self.log), key=self.log.index), sep="\n  ")


# ---------------- PRAMATRA helpers ----------------
DATA = os.path.join(HERE, "..", "data")
def fieldmap(name, h=2.2, cmap=("#0E1525", "#1f4f9a", "#6FA8FF", "#F2B84B", "#FFFFFF"), gamma=.7):
    """FDTD |H| map (Int32 dims, then UInt8 column-major, as written by MetaFD) as an ImageMobject, long axis horizontal"""
    raw = open(os.path.join(DATA, name), "rb").read(); d = np.frombuffer(raw[:8], np.int32); F = np.frombuffer(raw[8:], np.uint8).reshape(d[1], d[0]).astype(float)/255
    if F.shape[0] > F.shape[1]: F = F.T
    F = F**gamma; c = np.array([[int(x[i:i+2], 16) for i in (1, 3, 5)] for x in cmap], float); x = np.clip(F, 0, .9999)*(len(c)-1); i = x.astype(int); t = (x-i)[..., None]
    rgb = (c[i]*(1-t)+c[i+1]*t).astype(np.uint8); im = ImageMobject(rgb); im.set_resampling_algorithm(RESAMPLING_ALGORITHMS["bilinear"]); im.height = h; return im
def waveguides(n, L=10, sep=.5, color=BLUE_, w=4):
    return VGroup(*[Line(LEFT*L/2, RIGHT*L/2, color=color, stroke_width=w).shift(UP*(i-(n-1)/2)*sep) for i in range(n)])
def chip(rows=4, cols=4, s=.9, color=TEAL):
    """sites (dots) and link tiles (edges) of a rows x cols chip"""
    P = {(r, c): np.array([(c-(cols-1)/2)*s, ((rows-1)/2-r)*s, 0]) for r in range(rows) for c in range(cols)}
    E = [((r, c), (r, c+1)) for r in range(rows) for c in range(cols-1)] + [((r, c), (r+1, c)) for r in range(rows-1) for c in range(cols)]
    return Net(P, E, names={k: "" for k in P}, r=.16, edge=color, ew=3, eo=.9, label=False)
def bars(vals, labels, w=6, h=3, color=BLUE_, fs=22, fmt="%.2f", vmax=None):
    m = vmax or max(vals); bw = w/len(vals)*.7; g = VGroup()
    for i, (v, l) in enumerate(zip(vals, labels)):
        x = -w/2 + (i+.5)*w/len(vals); r = Rectangle(width=bw, height=max(h*v/m, .02), fill_color=color, fill_opacity=1, stroke_width=0).move_to([x, -h/2, 0], DOWN)
        g.add(VGroup(r, T(l, fs, MUTED).next_to([x, -h/2, 0], DOWN, .15), T(fmt % v, fs).next_to(r, UP, .1)))
    return g
