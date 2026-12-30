"""Shared look, narration timing and drawing helpers for the Sinai billiard video (framework of video/pramatra).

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
                   r"\newcommand{\um}{\,\mu\mathrm{m}}")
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
            elif isinstance(a, (list, tuple)) and any(isinstance(x, RT) for x in a):          # RT inside a list: the longest one sets the time
                r = max(x.rt for x in a if isinstance(x, RT)); a = [y for x in a for y in (x.a if isinstance(x, RT) else [x])]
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




# ---------------- billiard helpers ----------------
DATA = os.path.join(HERE, "..", "data")
S3 = math.sqrt(3)
def hexv(a=1.0):
    """corners of the regular hexagon of side a, as in the paper: two sides horizontal"""
    return [a*np.array([math.cos(k*PI/3), math.sin(k*PI/3), 0.0]) for k in range(6)]
def trace(x, y, th, n, r=0.76, a=1.0):
    """orbit of a point in the hexagon of side a with a centred disc of radius r*a (r=0: no disc), for drawing.
    Starts at (x, y) with direction angle th and returns n+1 points [(x, y, kind)], kind 'w' wall, 'd' disc, 's' start.
    Same rule as the paper's ray code: straight flight to the next collision, angle of reflection = angle of incidence."""
    V = hexv(a); P = np.array([x, y], float); d = np.array([math.cos(th), math.sin(th)]); out = [(P[0], P[1], "s")]
    for _ in range(n):
        best = (1e9, None, None)
        if r > 0:                                   # disc |P + t d| = r a
            b = P @ d; c = P @ P-(r*a)**2; q = b*b-c
            if q > 0:
                t = -b-math.sqrt(q)
                if t > 1e-9: best = (t, (P+t*d)/(r*a), "d")
        for k in range(6):                          # walls
            A = V[k][:2]; B = V[(k+1) % 6][:2]; e = B-A; nrm = np.array([e[1], -e[0]]); nrm /= np.linalg.norm(nrm)   # outward normal
            den = d @ nrm
            if den > 1e-12:
                t = ((A-P) @ nrm)/den
                if 1e-9 < t < best[0]: best = (t, nrm, "w")
        t, nrm, kind = best; P = P+t*d
        if kind == "d": P = P*(r*a/np.linalg.norm(P)); nrm = P/(r*a)        # back onto the disc: without this and the next line rounding errors grow at every visit to the disc
        d = d-2*(d @ nrm)*nrm; d /= np.linalg.norm(d); out.append((P[0], P[1], kind))
    return out
def birkhoff(pts, a=1.0):
    """(u, p) of the wall collisions of an orbit from trace(): u = arc length / perimeter, p = sine of the outgoing angle to the wall normal"""
    V = hexv(a); out = []
    for i in range(1, len(pts)-1):
        if pts[i][2] != "w": continue
        P = np.array(pts[i][:2]); Q = np.array(pts[i+1][:2]); d = (Q-P)/np.linalg.norm(Q-P)
        k = min(range(6), key=lambda k: abs(np.cross(V[(k+1) % 6][:2]-V[k][:2], P-V[k][:2])))
        e = V[(k+1) % 6][:2]-V[k][:2]; s = (P-V[k][:2]) @ e/(e @ e); tng = e/np.linalg.norm(e)
        out.append(((k+s)/6, float(d @ tng)))
    return out
class Table(VGroup):
    """hexagon of side `a` frame units with a disc of radius r*a, centre c.  Table.p(x, y) maps table coordinates (side 1) to the frame."""
    def __init__(s, a=2.6, r=0.76, c=ORIGIN, wall=GOLD, fill="#16233D", disc=MUTED, w=4):
        super().__init__(); s.a, s.r, s.c = a, r, np.array(c, float)
        s.poly = Polygon(*[s.c+v for v in hexv(a)], color=wall, stroke_width=w, fill_color=fill, fill_opacity=1); s.add(s.poly)
        if r > 0: s.disc = Circle(r*a, color=wall, stroke_width=w, fill_color=BG, fill_opacity=1).move_to(s.c); s.add(s.disc)
    def p(s, x, y): return s.c+s.a*np.array([x, y, 0.0])
    def path(s, pts, color=BLUE_, w=2.5, op=1.0):
        m = VMobject(color=color, stroke_width=w, stroke_opacity=op); m.set_points_as_corners([s.p(q[0], q[1]) for q in pts]); return m
    def orbit(s, x, y, th, n, **k): return s.path(trace(x, y, th, n, s.r), **k)
    def dots(s, pts, color=CORAL, rad=.05, kind="w"): return VGroup(*[Dot(s.p(q[0], q[1]), radius=rad, color=color) for q in pts if q[2] == kind])
def dat(name):
    """columns of a data file of the paper (LaTeX/data/billiards_*.dat copied to data/): dict name -> list of floats (nan kept)"""
    L = [l.split() for l in open(os.path.join(DATA, name)) if l.strip()]
    hd = L[0][1:] if L[0][0] in ("#", "%") else L[0]; rows = [l for l in L if l[0] not in ("#", "%") and not l[0][0].isalpha()]
    return {h: [float(r[i]) if i < len(r) else float("nan") for r in rows] for i, h in enumerate(hd)}
def image(name, h=4.0):
    im = ImageMobject(os.path.join(DATA, name)); im.set_resampling_algorithm(RESAMPLING_ALGORITHMS["bilinear"]); im.height = h; return im
def movie(name="field_movie.bin"):
    """frames of the wave simulation of the paper's solver (written by julia/MetaFD/scripts/99_billiard_video.jl): Int32 n, ny, nx, then n*ny*nx UInt8, 128 = zero field, 0 outside the cavity is marked by the mask frame (first frame)"""
    raw = np.fromfile(os.path.join(DATA, name), np.uint8); n, ny, nx = np.frombuffer(raw[:12].tobytes(), np.int32); return raw[12:].reshape(n, ny, nx)
def fieldimg(F, mask, h=5.2, lim=1.0, signed=False):
    """one frame (uint8, 128 = 0) as an image.  Default: strength of the field, smoothed over a wavelength (dark blue to gold to white);
    signed=True: blue negative, gold positive (wave fronts, fine stripes).  Outside the mask: background."""
    z = np.clip((F.astype(float)-128)/127/lim, -1, 1)
    if signed:
        a = np.abs(z)[..., None]; pos = np.array([242, 184, 75.]); neg = np.array([111, 168, 255.]); bg = np.array([22, 35, 61.]); rgb = np.where(z[..., None] > 0, bg+(pos-bg)*a, bg+(neg-bg)*a)
    else:
        a = np.abs(z); a = sum(np.roll(np.roll(a, i, 0), j, 1) for i in (-2, -1, 0, 1, 2) for j in (-2, -1, 0, 1, 2))/25; a = np.clip(1.9*a, 0, .9999)**.75
        c = np.array([[22, 35, 61], [31, 79, 154], [111, 168, 255], [242, 184, 75], [255, 255, 255]], float); x = a*(len(c)-1); i = x.astype(int); t = (x-i)[..., None]; rgb = c[i]*(1-t)+c[i+1]*t
    rgb[mask == 0] = np.array([14, 21, 37.])
    im = ImageMobject(rgb.astype(np.uint8)); im.set_resampling_algorithm(RESAMPLING_ALGORITHMS["bilinear"]); im.height = h; return im
def graph(xs, ys, w=5.5, h=3.2, color=BLUE_, xl="", yl="", logx=False, logy=False, xr=None, yr=None, dots=False, sw=3, fs=22, nx=5, ny=5):
    """small plot with Tex labels; returns VGroup(axes, curve, labels) with .ax and .c2p for more curves (use curve(g, xs, ys))"""
    f = (lambda v: math.log10(v)) ; X = [f(v) if logx else v for v in xs]; Y = [f(v) if logy else v for v in ys]
    xr = [f(v) if logx else v for v in xr] if xr else (min(X), max(X)); yr = [f(v) if logy else v for v in yr] if yr else (min(Y), max(Y))      # xr, yr are given in data units
    if logx: xr = [math.floor(xr[0]+1e-9), math.ceil(xr[1]-1e-9)]; nx = int(xr[1]-xr[0])
    if logy: yr = [math.floor(yr[0]+1e-9), math.ceil(yr[1]-1e-9)]; ny = int(yr[1]-yr[0])
    ax = Axes(x_range=[xr[0], xr[1], (xr[1]-xr[0])/nx], y_range=[yr[0], yr[1], (yr[1]-yr[0])/ny], x_length=w, y_length=h, tips=False,
              axis_config=dict(color=MUTED, stroke_width=2, include_ticks=True, tick_size=.05))
    g = VGroup(ax); g.ax, g.logx, g.logy = ax, logx, logy; g.add(curve(g, xs, ys, color, dots, sw)); lab = VGroup()       # g = (axes, curve, labels): g[1] and g[-2] are the curve
    def num(v, lg): return ("$10^{%d}$" % round(v)) if lg else ("%g" % round(v, 3))
    for i in range(nx+1):
        if logx and nx > 6 and i % 2: continue
        v = xr[0]+i*(xr[1]-xr[0])/nx; lab.add(T(num(v, logx), fs, MUTED).next_to(ax.c2p(v, yr[0]), DOWN, .12))
    for i in range(ny+1):
        if logy and ny > 6 and i % 2: continue
        v = yr[0]+i*(yr[1]-yr[0])/ny; lab.add(T(num(v, logy), fs, MUTED).next_to(ax.c2p(xr[0], v), LEFT, .12))
    if xl: lab.add(T(xl, fs+2, INK).next_to(ax, DOWN, .55))
    if yl: lab.add(T(yl, fs+2, INK).rotate(PI/2).next_to(ax, LEFT, .75))
    for axis, d in ((ax.x_axis, ax.c2p(xr[0], yr[0])-ax.c2p(xr[0], min(max(0, yr[0]), yr[1]))), (ax.y_axis, ax.c2p(xr[0], yr[0])-ax.c2p(min(max(0, xr[0]), xr[1]), yr[0]))):
        if np.linalg.norm(d) > 1e-6: lab.add(axis.copy().shift(d)); axis.set_stroke(opacity=0)    # Manim draws an axis through zero: show it at the lower left instead (the hidden one still defines c2p). Last in lab: the tick labels keep their places
    g.add(lab); g.lab = lab; return g
def curve(g, xs, ys, color=BLUE_, dots=False, sw=3):
    """a curve (or dots) in the coordinates of graph g; points with nan or outside a log axis are skipped"""
    P = []
    for x, y in zip(xs, ys):
        if x != x or y != y or (g.logx and x <= 0) or (g.logy and y <= 0): continue
        P.append(g.ax.c2p(math.log10(x) if g.logx else x, math.log10(y) if g.logy else y))
    if dots: return VGroup(*[Dot(p, radius=.045, color=color) for p in P])
    m = VMobject(color=color, stroke_width=sw); m.set_points_as_corners(P); return m
def listing(lines, size=22, color=INK, w=None):
    """monospace lines (already Tex-safe: use tx() for raw text)"""
    return VGroup(*[Tex(r"\texttt{%s}" % l, font_size=size, color=color) for l in lines]).arrange(DOWN, buff=.1, aligned_edge=LEFT)
def tx(s):
    """raw text -> Tex-safe"""
    for a, b in (("\\", r"\textbackslash "), ("_", r"\_"), ("%", r"\%"), ("&", r"\&"), ("#", r"\#"), ("$", r"\$"), ("{", r"\{"), ("}", r"\}"), ("^", r"\^{}"), ("~", r"\~{}"), ("<", r"$<$"), (">", r"$>$")): s = s.replace(a, b)
    return s
def grid(rows, size=24, colw=None, head=GOLD, buff=(.5, .22)):
    """a table from rows of Tex strings; first row is the heading"""
    cells = [[T(c, size, head if i == 0 else INK) for c in r] for i, r in enumerate(rows)]; n = len(rows[0])
    W = colw or [max(cells[i][j].width for i in range(len(rows))) for j in range(n)]; g = VGroup(); y = 0
    for i, r in enumerate(cells):
        x = 0; hh = max(c.height for c in r)
        for j, c in enumerate(r): c.move_to([x, y-hh/2, 0], LEFT); x += W[j]+buff[0]; g.add(c)
        y -= hh+buff[1]
        if i == 0: g.add(Line([0, y+buff[1]/2, 0], [sum(W)+buff[0]*(n-1), y+buff[1]/2, 0], color=MUTED, stroke_width=1.5))
    return g
def pill(text, color=TEAL, size=24): return box(T(text, size), color, buff=.14)
def arrow(a, b, color=MUTED, w=3): return Arrow(a, b, color=color, stroke_width=w, buff=.08, max_tip_length_to_length_ratio=.12)
