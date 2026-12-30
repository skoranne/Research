"""Part 6: the photonic chip (feeds, coherent detection, keying, modes, four cavities, parts, layout checks, crosstalk, entropy budget, package)."""
from common import *
from PIL import Image as PImg

def P(x, y): return np.array([x, y, 0.0])
def ln(*p, color=BLUE_, w=2.5, op=1.0):
    m = VMobject(color=color, stroke_width=w, stroke_opacity=op); m.set_points_as_corners([np.array(q, float) for q in p]); return m
def blk(text, w, h, at, color=MUTED, size=22):
    r = RoundedRectangle(corner_radius=.08, width=w, height=h, stroke_color=color, stroke_width=2.5, fill_color=PANEL, fill_opacity=1).move_to(at)
    return VGroup(r, T(text, size).move_to(r)) if text else VGroup(r)
def bar(w, h, at, color, edge=LEFT, op=1.0):
    return Rectangle(width=max(w, .03), height=max(h, .03), stroke_width=0, fill_color=color, fill_opacity=op).move_to(at, edge)
def flash(m, color=WHITE, w=6, tw=.3): return ShowPassingFlash(m.copy().set_stroke(color, w, 1), time_width=tw)
def early(cls, m, a=0.0, b=.3, rf=smooth, **k):
    """an animation squeezed into the part a..b of a longer play"""
    return cls(m, rate_func=squish_rate_func(rf, a, b), **k)
def swap(old, new): return [early(FadeOut, old, 0, .2), early(FadeIn, new, .2, .45)]
def hexr(th): return (S3/2)/math.cos((th % (PI/3))-PI/6)          # distance from the centre to the wall of the hexagon of side 1
def dark(name, g=.8):
    """a figure of the paper for the dark stage: lightness inverted, hues kept (white paper becomes the panel colour); RGBA uint8"""
    A = np.asarray(PImg.open(os.path.join(DATA, name)).convert("RGB")).astype(float)
    A = A+255-A.max(2, keepdims=True)-A.min(2, keepdims=True); A = 255*(np.clip(A, 0, 255)/255)**g
    A = np.maximum(A, np.array([22, 35, 61.])); return np.dstack([A, np.full(A.shape[:2], 255.)]).astype(np.uint8)
def still(A, h, at):
    im = ImageMobject(A); im.set_resampling_algorithm(RESAMPLING_ALGORITHMS["bilinear"]); im.height = h; im.move_to(at); return im
class Go(Animation):
    """move a ValueTracker to a value; the target is fixed when the animation begins (two .animate calls on one tracker, built before either plays, share one target)"""
    def __init__(s, tr, v, **k): s.v = v; super().__init__(tr, **k)
    def begin(s): s.v0 = s.mobject.get_value(); super().begin()
    def interpolate_mobject(s, alpha): s.mobject.set_value(s.v0+(s.v-s.v0)*s.rate_func(alpha))
class View:
    """a fixed window on a large picture; pan and zoom by trackers (cx, cy: centre as fractions of the picture, z: magnification)"""
    def __init__(s, A, h=6.2, at=ORIGIN):
        s.A = A; s.H, s.W = A.shape[:2]; s.cx, s.cy, s.z = ValueTracker(.5), ValueTracker(.5), ValueTracker(1.0)
        s.im = still(A, h, at); s.rim = Rectangle(width=s.im.width, height=h, color=MUTED, stroke_width=1.5).move_to(at)
    def live(s): s.im.add_updater(s.show)            # after the fade-in: an updater that sets pixels would undo the fade
    def show(s, m): B = s.crop(); m.pixel_array = B; m.orig_alpha_pixel_array = B[:, :, 3].copy()
    def crop(s):
        z = max(s.z.get_value(), 1.0); hw, hh = s.W/(2*z), s.H/(2*z)
        cx = min(max(s.cx.get_value()*s.W, hw), s.W-hw); cy = min(max(s.cy.get_value()*s.H, hh), s.H-hh)
        return s.A[int(round(cy-hh)):int(round(cy+hh)), int(round(cx-hw)):int(round(cx+hw))].copy()
    def to(s, cx, cy, z): return [Go(s.cx, cx), Go(s.cy, cy), Go(s.z, z)]
def cloud(n, lim, seed=6):
    """n samples of a circular Gaussian field with mean intensity one, all inside |E| < lim"""
    for sd in range(seed, seed+200):
        z = np.random.default_rng(sd).normal(size=(n, 2))/math.sqrt(2)
        if np.hypot(z[:, 0], z[:, 1]).max() < lim: return z
    return z
def plane(O, u, rmax=2.6, ring=True):
    """decision regions of the 2 x 8 keying: axes, eight sector limits, ring at 0.833 of the rms amplitude (u frame units)"""
    ax = VGroup(Line(O+LEFT*rmax*u, O+RIGHT*rmax*u, color=MUTED, stroke_width=2), Line(O+DOWN*rmax*u, O+UP*rmax*u, color=MUTED, stroke_width=2))
    sec = VGroup(*[Line(O, O+rmax*u*P(math.cos(k*PI/4), math.sin(k*PI/4)), color=MUTED, stroke_width=1.5) for k in range(8)])
    rg = Circle(.833*u, color=GOLD, stroke_width=3.5).move_to(O)
    return ax, sec, rg
def cell(O, u, ring, k, rmax=2.6, color=TEAL):
    a, b = (0, .833*u) if ring == 0 else (.833*u, rmax*u)
    return AnnularSector(inner_radius=a, outer_radius=b, angle=PI/4, start_angle=k*PI/4, fill_color=color, fill_opacity=.32, stroke_width=0).shift(O)

class S06(Talk):
    num, title, sub = 6, "The photonic chip", "from the laser to forty photodiodes"
    def construct(self):
        self.Q = dark("billiards_quad.png")
        self.opening("The cavity alone is not a chip. This part follows the light from the laser to the detectors, shows how amplitude and phase are read, "
                     "and puts four cavities on one chip. Every number here comes from simulation; nothing has been measured.")
        self.path(); self.shifter(); self.detect(); self.keying(); self.modes(); self.quad(); self.parts(); self.check(); self.cross(); self.budget(); self.package()
        self.closing("Six phases go in and ten complex numbers come out, read against reference light. | "
                     "A key wants strong light, an entropy source none. | "
                     "Four cavities share one laser and ten receivers, and the layout was checked against its netlist. | "
                     "All of this is simulation, and the package is a proposal.",
                     "Six phases in, ten complex numbers out, read against reference light",
                     "Key: strong light. Entropy source: no light. The same receivers",
                     "Four cavities share one laser and ten receivers; the layout is checked against its netlist",
                     "All of it is simulation; the package is a proposal")

    # ------------------------------------------------------------------ the path of the light
    def path(self):
        self.sec("The path of the light")
        y0 = -.35; C = P(0, y0); a = 1.05
        las = blk("laser", 1.2, .8, P(-6.0, y0), INK); lasl = T("940 nm", 20, MUTED).next_to(las, DOWN, .15)
        l0 = ln(P(-5.4, y0), P(-4.9, y0)); spl = blk(r"$1\times6$", .9, 2.0, P(-4.45, y0)); spll = T("splitter", 20, MUTED).next_to(spl, DOWN, .15)
        tb = Table(a=a, r=.76, c=C, w=3); ys = [y0+(2.5-i)*.42 for i in range(6)]
        fa, fb, ff, heat = VGroup(), VGroup(), VGroup(), VGroup()
        for i, y in enumerate(ys):
            th = PI-(2.5-i)*math.radians(14); e = C+(hexr(th)+.14)*a*P(math.cos(th), math.sin(th)); s = P(-4.0, y0+(2.5-i)*.3)
            fa.add(ln(s, P(-3.55, y), P(-1.8, y))); fb.add(ln(P(-1.8, y), e)); ff.add(ln(s, P(-3.55, y), P(-1.8, y), e))
            heat.add(bar(.9, .13, P(-3.15, y), CORAL))
        psl = T("six phase shifters", 20, MUTED).move_to(P(-2.7, ys[-1]-.45)); cavl = T("cavity", 20, MUTED).move_to(P(0, y0-1.25))
        cor = VGroup(*[Dot(tb.p(math.cos(k*PI/3), math.sin(k*PI/3)), radius=.07, color=BLUE_) for k in range(6)])
        V = hexv(1.0); rd = VGroup()
        for k, n in enumerate([2, 2, 1, 2, 2, 1]):
            for j in range(n):
                q = V[k]+(V[(k+1) % 6]-V[k])*(j+1)/(n+1); rd.add(Dot(tb.p(q[0], q[1]), radius=.055, color=TEAL))
        yh = [y0+(4.5-j)*.56 for j in range(10)]; reads, hyb, dio, stubs = VGroup(), VGroup(), VGroup(), VGroup()
        for j, y in enumerate(yh):
            th = (4.5-j)*math.radians(11); s = C+(hexr(th)+.14)*a*P(math.cos(th), math.sin(th))
            reads.add(ln(s, P(2.1, y), P(3.0, y), color=TEAL))
            hyb.add(Rectangle(width=.8, height=.38, stroke_color=LIME, stroke_width=2, fill_color=PANEL, fill_opacity=1).move_to(P(3.4, y)))
            dio.add(*[Dot(P(3.97+.15*k, y+.09), radius=.05, color=GOLD) for k in range(4)]); stubs.add(ln(P(5.1, y-.1), P(3.8, y-.1), color=VIO))
        ref = ln(P(-6.0, y0+.4), P(-6.0, 2.95), P(5.1, 2.95), P(5.1, yh[-1]-.1), color=VIO)
        hybl = T("ten hybrids, forty diodes", 20, MUTED).move_to(P(3.7, -3.5)); refl = T("reference light", 20, VIO).move_to(P(-1.0, 2.68))
        gl = Table(a=a, r=.76, c=C, w=3, fill="#3B6FC4")                                   # light in the cavity
        VGroup(las, lasl, l0, spl, spll, tb, fa, fb, ff, heat, psl, cavl, cor, rd, reads, hyb, dio, stubs, ref, hybl, refl, gl).shift(RIGHT*.55)
        self.beat("Start with the laser. | A splitter divides its light into six guides, | and each guide passes a phase shifter. | The six guides feed the cavity, one at each corner.",
                  [las, lasl], [Create(l0), spl, spll, Create(fa)], [LaggedStart(*[GrowFromEdge(h, LEFT) for h in heat], lag_ratio=.15), psl], [tb, cavl, Create(fb), FadeIn(cor, scale=2.5)])
        self.beat("Ten other openings in the wall let the light out. | Each ends in a mixer called a ninety degree hybrid, with four photodiodes behind it. | "
                  "Part of the laser light never enters the cavity. | It runs around the outside as reference light and meets every reading in its hybrid.",
                  [FadeIn(rd, scale=2.5), Create(reads)], [LaggedStart(*[FadeIn(h) for h in hyb], lag_ratio=.1), LaggedStart(*[FadeIn(d, scale=2) for d in dio], lag_ratio=.03), hybl],
                  [RT(3.5, Create(ref, rate_func=linear)), early(FadeIn, refl, .3, .6)], Create(stubs))
        ch = pill("challenge: the six phases", CORAL, 24).move_to(P(-3.6, -2.75)); fr = pill("frame: one sample of all ten outputs", TEAL, 24).move_to(P(-3.0, -3.45))
        self.beat("The six phases have a name: the challenge. They select one pattern of light in the cavity. | One sample of all ten outputs is called a frame.",
                  [RT(4, LaggedStart(flash(l0), AnimationGroup(*[flash(f, tw=.25) for f in ff]), FadeIn(gl, rate_func=there_and_back), lag_ratio=.55)), early(FadeIn, ch, 0, .25), early(Indicate, heat, .1, .5, rf=there_and_back, color=GOLD, scale_factor=1.0)],
                  [RT(3.5, LaggedStart(AnimationGroup(*[flash(r, tw=.3) for r in reads], flash(ref, WHITE, 6, .15)), AnimationGroup(*[Indicate(d, color=WHITE, scale_factor=1.7) for d in dio]), lag_ratio=.6)), early(FadeIn, fr, 0, .25)])

    # ------------------------------------------------------------------ a phase shifter
    def shifter(self):
        self.sec("A phase shifter")
        yg, x0, x1, k = -.9, -2.5, 2.5, 2*PI/.9
        guide = Rectangle(width=12.6, height=.74, stroke_color=BLUE_, stroke_width=2, fill_color="#16233D", fill_opacity=1).move_to(P(0, yg))
        h = ValueTracker(0); t = ValueTracker(0); t.add_updater(lambda m, dt: m.increment_value(dt))
        def wav(on, color, w, op):
            def f():
                X = np.linspace(-6.2, 6.2, 380); ph = PI*h.get_value()*np.clip((X-x0)/(x1-x0), 0, 1)*on
                return ln(*[P(x, yg+.25*math.sin(k*x+p-2.4*t.get_value())) for x, p in zip(X, ph)], color=color, w=w, op=op)
            return always_redraw(f)
        ghost = wav(0, MUTED, 1.5, .8); lit = wav(1, BLUE_, 3.2, 1)
        heater = Rectangle(width=x1-x0, height=.28, stroke_color=CORAL, stroke_width=2, fill_color=CORAL, fill_opacity=.2).move_to(P(0, yg+.85))
        glow = heater.copy().set_fill(CORAL, 0).set_stroke(width=0)
        rays = VGroup(*[ln(P(x, yg+.68), P(x, yg+.42), color=CORAL, w=3) for x in np.linspace(x0+.4, x1-.4, 8)]); rays.set_stroke(opacity=0)
        dim = DoubleArrow(P(x0, yg+1.45), P(x1, yg+1.45), color=MUTED, stroke_width=2, buff=0, tip_length=.18); diml = T(r"heater above the guide, 500$\um$ long", 26).next_to(dim, UP, .12)
        gl = T("guide, seen from the side", 22, BLUE_).move_to(P(-4.6, yg-.65)); gh = T("grey: the wave without heat", 22, MUTED).move_to(P(4.3, yg-.65))
        dc = P(5.3, 2.0); dial = VGroup(Circle(.62, color=MUTED, stroke_width=2).move_to(dc), Line(dc, dc+RIGHT*.62, color=MUTED, stroke_width=2))
        hand = Line(dc, dc+RIGHT*.62, color=GOLD, stroke_width=5); hand.add_updater(lambda m: m.put_start_and_end_on(dc, dc+.62*P(math.cos(PI*h.get_value()), math.sin(PI*h.get_value()))))
        dl = T("phase at the exit", 20, MUTED).next_to(dial, DOWN, .15)
        p1 = pill("97 mW: half a turn of the phase", GOLD, 26).move_to(P(-3.2, -2.9)); p2 = pill(r"time constant 6 $\mu$s", TEAL, 26).move_to(P(3.0, -2.9))
        self.play(FadeIn(guide), run_time=.5); self.add(t, ghost, lit, rays, glow)
        self.beat("A phase shifter is a heater above the guide, five hundred micrometres long. | Heat raises the refractive index a little, so the wave under the heater becomes shorter "
                  "and leaves with a later phase. | Ninety seven milliwatts give half a turn, with a time constant of six microseconds.",
                  [heater, dim, diml, gl, dial, hand, dl], [RT(6, h.animate.set_value(1), glow.animate.set_fill(CORAL, 1), rays.animate.set_stroke(opacity=1)), early(FadeIn, gh, .3, .5)], [p1, p2])
        for m in (t, ghost, lit, hand): m.clear_updaters()
        self.remove(t, h)

    # ------------------------------------------------------------------ coherent detection
    def detect(self):
        self.sec("Reading amplitude and phase")
        dc = P(2.5, .6); th = ValueTracker(.6); th.add_updater(lambda m, dt: m.increment_value(1.7*dt))
        def sp(): return dc+1.15*P(math.cos(th.get_value()), math.sin(th.get_value()))
        spin = Line(dc, sp(), color=TEAL, stroke_width=5); spin.add_updater(lambda m: m.set_points_as_corners([dc, sp()]))
        ib = bar(.55, 1.7, P(5.0, -.55), GOLD, DOWN)
        demo = VGroup(Circle(1.15, color=MUTED, stroke_width=2).move_to(dc), T("field: the phase turns", 22, TEAL).move_to(dc+UP*1.5), ib, T("intensity: constant", 22, GOLD).next_to(ib, UP, .15),
                      T(r"a photodiode alone measures $|E|^2$: no phase", 24, MUTED).move_to(P(3.6, -1.3)))
        hb = blk(r"90$^\circ$ hybrid", 1.9, 2.2, P(-3.9, .55), LIME); sig = ln(P(-6.7, 1.1), P(-4.85, 1.1), color=TEAL); rf = ln(P(-6.7, 0), P(-4.85, 0), color=VIO)
        sl = T("signal", 22, TEAL).next_to(sig, UP, .1); rl = T("reference", 22, VIO).next_to(rf, DOWN, .1)
        yo = [1.35, .85, .25, -.25]; outs = VGroup(*[ln(P(-2.95, y), P(-2.2, y), color=MUTED) for y in yo])
        dio = VGroup(*[VGroup(Square(.3, stroke_width=0, fill_color=GOLD if i < 2 else LIME, fill_opacity=1).move_to(P(-2.05, y)), T(str(i+1), 18, BG).move_to(P(-2.05, y))) for i, y in enumerate(yo)])
        nd = VGroup(*[VGroup(Circle(.2, color=c, stroke_width=2.5).move_to(P(-.9, y)), M("-", size=30, color=c).move_to(P(-.9, y)), ln(P(-1.9, y+.25), P(-1.1, y+.05), color=c, w=2), ln(P(-1.9, y-.25), P(-1.1, y-.05), color=c, w=2))
                      for y, c in ((1.1, GOLD), (0, LIME))])
        e1 = M(r"I_1-I_2\;\propto\;|E_{\rm ref}|\,|E|\cos\varphi", size=34, color=GOLD).move_to(P(-6.5, -1.75), LEFT)
        e2 = M(r"I_3-I_4\;\propto\;|E_{\rm ref}|\,|E|\sin\varphi", size=34, color=LIME).move_to(P(-6.5, -2.65), LEFT)
        O = P(3.5, -.35); R = 2.7
        ax = VGroup(Arrow(O+LEFT*R, O+RIGHT*R, buff=0, stroke_width=2, color=MUTED, max_tip_length_to_length_ratio=.03), Arrow(O+DOWN*R, O+UP*R, buff=0, stroke_width=2, color=MUTED, max_tip_length_to_length_ratio=.03))
        xl = M("I_1-I_2", size=26, color=GOLD).next_to(O+RIGHT*R, DOWN, .15).shift(LEFT*.3); yl = M("I_3-I_4", size=26, color=LIME).next_to(O+UP*R, RIGHT, .15).shift(DOWN*.15)
        ph = ValueTracker(math.radians(38)); am = ValueTracker(2.0)
        def pt(): return O+am.get_value()*P(math.cos(ph.get_value()), math.sin(ph.get_value()))
        def fx(): q = pt(); return P(q[0], O[1])
        def fy(): q = pt(); return P(O[0], q[1])
        # updaters change the geometry only: one that sets the style (become) would undo a fade-in
        rad = Line(O, pt(), color=BLUE_, stroke_width=4); rad.add_updater(lambda m: m.set_points_as_corners([O, pt()]))
        cx = Line(O, fx(), color=GOLD, stroke_width=7); cx.add_updater(lambda m: m.set_points_as_corners([O, fx()]))
        cy = Line(O, fy(), color=LIME, stroke_width=7); cy.add_updater(lambda m: m.set_points_as_corners([O, fy()]))
        d1 = Line(pt(), fx(), color=MUTED, stroke_width=1.5); d1.add_updater(lambda m: m.set_points_as_corners([pt(), fx()]))
        d2 = Line(pt(), fy(), color=MUTED, stroke_width=1.5); d2.add_updater(lambda m: m.set_points_as_corners([pt(), fy()]))
        tip = Dot(pt(), radius=.1, color=INK); tip.add_updater(lambda m: m.move_to(pt()))
        arc = Arc(radius=.55, start_angle=0, angle=ph.get_value(), arc_center=O, color=MUTED, stroke_width=2.5); arc.add_updater(lambda m: m.set_points(Arc(radius=.55, start_angle=0, angle=ph.get_value() % TAU, arc_center=O).points))
        leg = T("distance from the centre: amplitude; angle: phase", 22, MUTED).move_to(P(3.5, -3.45))
        self.add(th)
        self.beat("A photodiode measures intensity only: how strong the light is, but not its phase. | So each output is mixed with the reference light. "
                  "The hybrid adds the two with four different phase steps, and four diodes measure the sums.",
                  [Create(sig), sl, demo, spin], [Create(rf), rl, hb, Create(outs), LaggedStart(*[FadeIn(d, scale=1.5) for d in dio], lag_ratio=.25)])
        self.beat("The difference of the first pair is proportional to the amplitude times the cosine of the phase. | The difference of the second pair gives the sine. | "
                  "Together they are one point in a plane: its distance from the centre is the amplitude, its angle the phase. | When the field changes, the point moves.",
                  [nd[0], e1, FadeOut(demo), FadeOut(spin)], [nd[1], e2], [ax, xl, yl, rad, d1, d2, cx, cy, arc, tip, leg],
                  RT(6, ph.animate(rate_func=smooth).set_value(math.radians(38+275)), am.animate(rate_func=there_and_back).set_value(1.0)))
        for m in (rad, cx, cy, d1, d2, tip, arc, th, spin): m.clear_updaters()
        self.remove(ph, am, th)

    # ------------------------------------------------------------------ equiprobable keying
    def keying(self):
        self.sec("Equiprobable keying")
        O = P(-3.4, -.45); u = 1.12; ax, sc, rg = plane(O, u); z = cloud(360, 2.45)
        dots = VGroup(*[Dot(O+u*P(x, y), radius=.04, color=INK, fill_opacity=.9) for x, y in z]); r = np.hypot(z[:, 0], z[:, 1])
        inner = VGroup(*[d for d, q in zip(dots, r) if q < .833]); outer = VGroup(*[d for d, q in zip(dots, r) if q >= .833])
        c1 = card("The field at one output", "a sum of many waves, a Gaussian variable: its phase is uniform, its intensity follows the exponential law (part 5)", w=5.2, bs=26)
        c1.next_to(P(3.6, 3.3), DOWN, 0)
        f = M(r"|E|_k=\sqrt{-\bar I\,\ln(1-k/R)}", size=34); fl = T(r"two rings: the limit lies at \textbf{0.833} of the rms amplitude", 26, GOLD, w=5.4)
        fg = col(f, fl, buff=.25).move_to(P(3.6, -.15))
        res = col(T("16 cells, all equally likely", 26, TEAL), T("4 bits per reading, 40 bits per frame of ten", 24), buff=.2).move_to(P(3.6, -2.2))
        rng = np.random.default_rng(3); hop = [cell(O, u, int(a), int(b)) for a, b in zip(rng.integers(0, 2, 10), rng.integers(0, 8, 10))]
        self.beat("To turn a point into bits, divide the plane. | The field of the cavity is a Gaussian variable, as part five showed: phase uniform, intensity exponential.",
                  ax, [RT(5, LaggedStart(*[FadeIn(d, scale=.3) for d in dots], lag_ratio=.02)), early(FadeIn, c1, 0, .25)])
        self.beat("Cut the angle into eight equal sectors, | and draw one ring so that half of the points fall inside. It lies at zero point eight three three of the root mean square amplitude. | "
                  "That makes sixteen cells, and for a Gaussian field all are equally likely: four bits per reading, forty per frame.",
                  Create(sc), [Create(rg), inner.animate.set_color(BLUE_), outer.animate.set_color(GOLD), fg],
                  [RT(6, LaggedStart(*[FadeIn(c, rate_func=there_and_back) for c in hop], lag_ratio=.4)), early(FadeIn, res, 0, .2)])
        c2 = card("Where it is used", "in the entropy mode, and to compare chips. The key itself is formed differently (part 7).", w=5.2, color=TEAL, bs=26).next_to(P(3.6, 3.3), DOWN, 0)
        self.beat("This keying serves the entropy mode. The key itself is formed differently, as part seven will show.", [FadeOut(c1), FadeIn(c2)])

    # ------------------------------------------------------------------ three modes
    def modes(self):
        self.sec("Three ways to use the chip")
        g = grid([["Mode", "Uncertainty from", "What it needs"], ["Device key", "errors of manufacture", "a reading that repeats"],
                  ["Entropy source", "shot noise of the reference light", "noise model, health tests, conditioning"],
                  ["Seeded generator", "a secret seed only", "no advantage over software: not used"]], size=26, buff=(.6, .45))
        if g.width > 12.6: g.scale_to_fit_width(12.6)
        g.move_to(P(0, .3)); R = [VGroup(*g[0:4]), VGroup(*g[4:7]), VGroup(*g[7:10]), VGroup(*g[10:13])]; R[3].set_color(MUTED); g[4].set_color(GOLD); g[7].set_color(TEAL)
        self.beat("A passive cavity with a fixed input gives a fixed output. Where the uncertainty enters decides what the chip is. | As a device key, it comes from manufacture, "
                  "and the reading must repeat. | As an entropy source, it comes from the shot noise of the reference light, with the challenge off. | A generator with a secret seed has no advantage over software, and is not used.", *R)
        self.wipe()
        d = dat("billiards_cond.dat"); g = graph(d["photons"], d["a"], w=6.2, h=3.9, logx=True, xl="photons per reading", yl="bits left, of 4", yr=(0, 4), ny=4).move_to(P(-3.0, -.45))
        g.ax.y_axis.set_opacity(0)                                         # graph() draws the y axis at 10^0, in the middle of this range: draw it at the left edge
        yx = VGroup(Line(g.ax.c2p(-2, 0), g.ax.c2p(-2, 4), color=MUTED, stroke_width=2), *[Line(g.ax.c2p(-2, v), g.ax.c2p(-2, v)+RIGHT*.08, color=MUTED, stroke_width=2) for v in range(1, 5)])
        q = [g.ax.c2p(-2, d["a"][0]), g.ax.c2p(1, d["a"][3]), g.ax.c2p(3, d["a"][5])]; D = [Dot(p, radius=.09, color=c) for p, c in zip(q, (TEAL, GOLD, GOLD))]
        l0 = T(r"\textbf{4.00} with no signal", 24, TEAL).next_to(q[0], RIGHT, .25); l1 = T(r"\textbf{0.76}", 24, GOLD).next_to(q[1], UR, .12); l2 = T(r"\textbf{0.07}", 24, GOLD).next_to(q[2], UP, .2)
        att = card("The attacker", "knows the cavity and the challenge. How many of the four bits of a reading are left to guess?", w=4.9, color=CORAL, bs=26).next_to(P(3.7, 2.9), DOWN, 0)
        self.beat("The two modes pull in opposite directions. Take an attacker who knows the cavity and the challenge. How many of the four bits of a reading are left to guess? | "
                  "With no signal, vacuum noise fills all cells evenly: four point zero zero bits. | With ten photons per reading, zero point seven six. With a thousand, zero point zero seven.",
                  [g[0], yx, g[2], att], [RT(3, Create(g[1], rate_func=linear)), early(FadeIn, D[0], 0, .2), early(FadeIn, l0, 0, .3)], [LaggedStart(AnimationGroup(FadeIn(D[1], scale=2), FadeIn(l1)), AnimationGroup(FadeIn(D[2], scale=2), FadeIn(l2)), lag_ratio=.6)])
        pa = pill("device key: strong light, repeatable", GOLD, 24); pb = pill("entropy source: no light, random", TEAL, 24)
        pp = col(pa, pb, buff=.2).move_to(P(3.7, 2.0))
        qu = card("In the words of the paper", "The cavity does not create the entropy; it spreads it over readings and binds it to the device.", w=4.9, bs=26).move_to(P(3.7, -.9))
        self.beat("Strong light makes a reading repeatable, which a key needs. No light makes it random, which an entropy source needs. | The cavity does not create the entropy. "
                  "It spreads it over the readings and binds it to the device.", [FadeOut(att), FadeIn(pp)], qu)

    # ------------------------------------------------------------------ four cavities on one chip
    def quad(self):
        self.sec("Four cavities on one chip")
        v = View(self.Q, 6.3, P(-3.2, -.5)); top = P(3.75, 2.9)
        def cap(h, b, c=GOLD): return card(h, b, w=5.0, color=c, bs=26).next_to(top, DOWN, 0)
        c = [cap("The layout", r"3.53 mm $\times$ 3.19 mm, 59 pads; four cavities of the same design"),
             cap("Challenge light", "the laser enters at the bottom left, through a tunable tap", BLUE_),
             cap("Challenge light", "a tree of splitters sends a quarter to each group of six phase shifters (red bars)", BLUE_),
             cap("Four cavities", "the red squares are the heaters that lie over them"),
             cap("Thirty couplers", "two stages join the readings of the four cavities into ten guides", TEAL),
             cap("Ten hybrids", "four photodiodes each; the reference light arrives around the outside and crosses no other guide", LIME),
             cap("Laser lock", "a ring filter at the bottom", VIO),
             cap("No optical switch", "all four cavities stay lit and are read one after another; the other three give a constant that drops out")]
        self.beat("One cavity does not hold enough secret for a key of one hundred and twenty eight bits. So the chip has four. | "
                  "Its layout measures three point five three by three point one nine millimetres, with fifty nine pads.", [v.im, v.rim], c[0])
        v.live()
        self.beat("The laser enters at the bottom left, through a tap that divides it between reference and challenge. | "
                  "A tree of splitters sends a quarter of the challenge light to each group of six phase shifters, the red bars.",
                  [RT(4, *v.to(.167, .833, 3.0))]+swap(c[0], c[1]), [RT(4, *v.to(.28, .47, 1.8))]+swap(c[1], c[2]))
        self.beat("Each group feeds one cavity, under the red square of its heater. | "
                  "The readings of the four cavities meet in the centre, where thirty couplers in two stages join them into ten guides.",
                  [RT(4, *v.to(.36, .40, 4.0))]+swap(c[2], c[3]), [RT(4, *v.to(.59, .50, 2.6))]+swap(c[3], c[4]))
        self.beat("On the right are the ten hybrids, each with four photodiodes. The reference light arrives here around the outside and crosses no other guide. | "
                  "At the bottom is the ring that locks the laser.",
                  [RT(4, *v.to(.79, .40, 2.4))]+swap(c[4], c[5]), [RT(4, *v.to(.387, .875, 4.0))]+swap(c[5], c[6]))
        x = 1.2; b1 = bar(5.0, .3, P(x, -1.45), BLUE_); b2 = bar(5.0*640/12000, .3, P(x, -2.55), CORAL)
        t1 = T("one cavity: 12000 photons", 24).next_to(b1, UP, .12, aligned_edge=LEFT); t2 = T("four cavities: 640 photons in 2 ns", 24).next_to(b2, UP, .12, aligned_edge=LEFT)
        t3 = T(r"per reading; 1\,\% of the laser light is challenge", 20, MUTED).move_to(P(x, -3.2), LEFT)
        self.beat("There is no optical switch. All four cavities stay lit and are read one after another; the light of the other three is a constant that drops out. | "
                  "The price is light: a reading gets six hundred and forty photons in two nanoseconds, instead of twelve thousand with one cavity. | "
                  "Longer averaging makes up for it.",
                  [RT(4, *v.to(.5, .5, 1.0))]+swap(c[6], c[7]), [t1, GrowFromEdge(b1, LEFT), t2, GrowFromEdge(b2, LEFT), t3])
        v.im.clear_updaters(); self.remove(v.cx, v.cy, v.z); self.wipe()
        cv = still(dark("billiards_layout_cavity.png"), 6.2, P(-3.3, -.5)); rim = Rectangle(width=cv.width, height=cv.height, color=MUTED, stroke_width=1.5).move_to(cv)
        L = col(T(r"\textbf{One cavity}", 30, GOLD), T("orange: copper walls around the hexagon and the disc", 26, w=5.2), T("light blue: the nitride film and the guides", 26, w=5.2),
                T("six feeds, ten readings, and the first crossings", 26, w=5.2), T("the square above it: the heater", 26, MUTED, w=5.2), buff=.3).move_to(P(3.6, -.3))
        self.beat("Here is one cavity up close: | copper walls around hexagon and disc, six feeds, ten readings, and the first crossings.", [cv, rim, L[0]], LaggedStart(*[FadeIn(m) for m in L[1:]], lag_ratio=.5))

    # ------------------------------------------------------------------ parts in three dimensions
    def parts(self):
        self.sec("The parts in three dimensions")
        rows = [(r"90$^\circ$ bend of 20$\um$", .008, "0.008"), ("crossing", .03, "0.03"), (r"$1\times2$ splitter", .07, "0.07"), ("coupler", .09, "0.09"),
                (r"$1\times6$ splitter", .29, "0.29"), (r"$1\times10$ splitter", .29, "0.29"), ("opening in the copper wall", .31, "0.31"), ("hybrid", .33, "0.33")]
        xb = -2.3; sc = 7.2/.33; L, B, Vv = VGroup(), VGroup(), VGroup()
        for i, (n, val, s) in enumerate(rows):
            y = 2.45-.55*i; c = TEAL if val < .1 else GOLD
            L.add(T(n, 24).move_to(P(xb-.3, y), RIGHT)); b = bar(val*sc, .3, P(xb, y), c); B.add(b); Vv.add(T(s+" dB", 24, c).next_to(b, RIGHT, .15))
        hd = T("loss of each part, three-dimensional simulation", 22, MUTED).move_to(P(2.6, 3.2))
        self.beat("Every part was simulated with the full Maxwell equations in three dimensions. Here are the losses in decibels. | Bend, crossing, small splitter and coupler "
                  "each lose less than a tenth. | The large splitters, the opening in the copper wall and the hybrid lose about three tenths.",
                  [L, hd], [LaggedStart(*[AnimationGroup(GrowFromEdge(B[i], LEFT), FadeIn(Vv[i])) for i in range(4)], lag_ratio=.3)],
                  [LaggedStart(*[AnimationGroup(GrowFromEdge(B[i], LEFT), FadeIn(Vv[i])) for i in range(4, 8)], lag_ratio=.3)])
        yb = -2.45; hx = Rectangle(width=6.6, height=.4, stroke_color=LIME, stroke_width=2.5, fill_color=PANEL, fill_opacity=1).move_to(P(.6, yb))
        io = VGroup(ln(P(-3.4, yb+.1), P(-2.7, yb+.1), color=TEAL), ln(P(-3.4, yb-.1), P(-2.7, yb-.1), color=VIO), *[ln(P(3.9, yb+dy), P(4.6, yb+dy), color=GOLD if dy > 0 else LIME) for dy in (.15, .05, -.05, -.15)])
        hl = T(r"hybrid: a box 8.0$\um$ by 132.0$\um$ (to scale)", 22, MUTED).next_to(hx, UP, .1)
        p1 = pill(r"guides 0.38$\um$ wide", BLUE_, 24).move_to(P(-4.6, -3.35)); p2 = pill(r"quadratures 3.7$^\circ$ away from 90$^\circ$: fixed, removed by a $2\times2$ matrix", GOLD, 24).move_to(P(2.0, -3.35))
        self.beat("The guides are zero point three eight micrometres wide. | The hybrid is a box eight micrometres wide and one hundred and thirty two long. | "
                  "Its quadratures miss ninety degrees by three point seven degrees: a fixed error, which a small matrix removes.", p1, [hx, io, hl], p2)

    # ------------------------------------------------------------------ checking the layout
    def check(self):
        self.sec("Checking the layout")
        pic = still(self.Q, 5.8, P(-3.5, -.5)); rim = Rectangle(width=pic.width, height=pic.height, color=MUTED, stroke_width=1.5).move_to(pic)
        scan = Line(pic.get_corner(UL), pic.get_corner(DL), color=TEAL, stroke_width=4); scan2 = Line(pic.get_corner(UR), pic.get_corner(DR), color=GOLD, stroke_width=4)
        def big(n, c, s, y): return VGroup(T(r"\textbf{%s}" % n, 60, c), T(s, 24, w=3.9)).arrange(RIGHT, buff=.35).move_to(P(.3, y), LEFT)
        n1 = big("189", TEAL, "optical connections: guides traced through the crossings and compared with the netlist", 1.8)
        n2 = big("144", GOLD, "metal contacts: every photodiode, heater and pad", -.1)
        n3 = T("geometric rules: no error (the rules are assumed)", 22, MUTED).move_to(P(.3, -1.6), LEFT)
        self.beat("A program draws the layout from the simulated part sizes, and a second one checks the finished file alone. | It traces the guides through all crossings "
                  "and compares them with the netlist: one hundred and eighty nine optical connections. | It traces the metal to every diode, heater and pad: one hundred and forty four contacts.",
                  [pic, rim], [RT(5, scan.animate(rate_func=linear).shift(RIGHT*pic.width)), early(FadeIn, n1, .1, .4)],
                  [RT(5, scan2.animate(rate_func=linear).shift(LEFT*pic.width)), early(FadeOut, scan, 0, .1), early(FadeIn, n2, .1, .4), early(FadeIn, n3, .6, .85)])
        self.wipe(pic, rim)
        def icon(kind, at):
            g = VGroup()
            if kind == 0: g.add(ln(P(-1, 0), P(-.18, 0), w=5), ln(P(.18, 0), P(1, 0), w=5))
            if kind == 1: g.add(ln(P(-1, .16), P(1, .16), w=5), ln(P(-1, -.16), P(1, -.16), w=5), bar(.22, .32, P(0, 0), BLUE_, ORIGIN))
            if kind == 2: g.add(ln(P(-1, 0), P(1, 0), w=5), ln(P(0, .45), P(0, .14), w=5), ln(P(0, -.14), P(0, -.45), w=5))
            if kind == 3: g.add(ln(P(-.8, 0), P(-.15, 0), color=MUTED, w=5), ln(P(.15, 0), P(.8, 0), color=MUTED, w=5), bar(.3, .3, P(-.95, 0), MUTED, ORIGIN), bar(.3, .3, P(.95, 0), MUTED, ORIGIN))
            if kind == 4: g.add(ln(P(-1, .16), P(1, .16), color=CORAL, w=5), ln(P(-1, -.16), P(1, -.16), color=CORAL, w=5), bar(.22, .32, P(0, 0), CORAL, ORIGIN))
            return g.move_to(at)
        at = [P(1.6, 1.9), P(5.0, 1.9), P(1.6, .35), P(5.0, .35)]; names = ["a gap", "two joined guides", "a missing crossing", "an open wire"]
        ic = [VGroup(icon(k, at[k]), T(names[k], 20, MUTED).move_to(at[k]+DOWN*.65)) for k in range(4)]
        tk = VGroup(*[ln(P(-.14, 0), P(-.04, -.12), P(.18, .16), color=TEAL, w=6).move_to(at[k]+RIGHT*1.35) for k in range(4)])
        hd = T(r"\textbf{13} faults planted, among them", 26).move_to(P(3.3, 2.95)); fd = pill(r"all \textbf{13} found", TEAL, 28).move_to(P(3.3, -.95))
        sh = VGroup(icon(4, P(1.4, -2.55)), T("one real short between heater lines, found during the design", 24, CORAL, w=3.4).move_to(P(4.6, -2.55)))
        self.beat("Does the check itself work? Thirteen faults were planted: a gap, two joined guides, a missing crossing, an open wire. | It found all thirteen. | "
                  "And during the design it found a real short between heater lines.",
                  [early(FadeIn, hd, 0, .2), RT(4.5, LaggedStart(*[FadeIn(i) for i in ic], lag_ratio=.6))], [LaggedStart(*[Create(k) for k in tk], lag_ratio=.3), fd], sh)

    # ------------------------------------------------------------------ crosstalk
    def cross(self):
        self.sec("Crosstalk at the crossings")
        v = View(self.Q, 6.3, P(-3.2, -.5))
        def big(n, s, y): return VGroup(T(r"\textbf{%s}" % n, 60, BLUE_), T(s, 26, w=3.6)).arrange(RIGHT, buff=.35).move_to(P(.8, y), LEFT)
        s1 = big("195", "crossings on the chip", 2.2); s2 = big("21", "at most, on the way of one reading", .9)
        cd = card("Not harmless", "At each crossing a little light changes guides. It is linear, but the two guides have different lengths: their phases drift apart with temperature.", w=5.0, color=CORAL, bs=26).move_to(P(3.75, -1.9))
        self.play(FadeIn(v.im), FadeIn(v.rim), run_time=.6); v.live()
        self.beat("Guides cross one hundred and ninety five times, and one reading passes up to twenty one crossings. | At each a little light changes guides. That is linear, but not harmless: "
                  "the two guides differ in length, so their phases drift apart with temperature.",
                  [RT(6, *v.to(.47, .40, 3.2)), early(FadeIn, s1, .05, .3), early(FadeIn, s2, .5, .7)], cd)
        v.im.clear_updaters(); self.remove(v.cx, v.cy, v.z); self.wipe()
        def xing(c, wm, L=1.9, w0=.16, color="#3B6FC4"):
            pts = [(-L, w0/2), (-.9, w0/2), (0, wm/2), (.9, w0/2), (L, w0/2), (L, -w0/2), (.9, -w0/2), (0, -wm/2), (-.9, -w0/2), (-L, -w0/2)]
            h = Polygon(*[P(x, y) for x, y in pts], stroke_width=0, fill_color=color, fill_opacity=1); return VGroup(h, h.copy().rotate(PI/2)).move_to(c)
        def lit(c, leak, L=1.9):
            a = [flash(Line(c+LEFT*L, c+RIGHT*L), WHITE, 7, .35)]
            if leak: a += [early(ShowPassingFlash, Line(c, c+UP*L).set_stroke(CORAL, leak, 1), .45, 1, time_width=.5), early(ShowPassingFlash, Line(c, c+DOWN*L).set_stroke(CORAL, leak, 1), .45, 1, time_width=.5)]
            return a
        ca, cb = P(-3.5, .75), P(3.5, .75); xa, xb = xing(ca, .44), xing(cb, .66)
        ta = T("first crossing", 26).move_to(P(-3.5, 3.0)); tb = T(r"wider crossing: 1.5$\um$ in the middle", 26).move_to(P(3.5, 3.0))
        da = T(r"\textbf{$-$47 dB} into the other guide", 26, CORAL).move_to(P(-3.5, -1.6)); db = T(r"\textbf{$-$62 dB} into the other guide", 26, TEAL).move_to(P(3.5, -1.6))
        def meter(cx, n, c):
            o = Rectangle(width=5.0, height=.34, stroke_color=MUTED, stroke_width=2).move_to(P(cx, -2.4)); f = bar(5.0*n/10752, .34, o.get_left(), c)
            return o, f, T(r"\textbf{%d} of 10752 numbers wrong" % n, 26, c).move_to(P(cx, -3.1))
        oa, fa, la = meter(-3.5, 931, CORAL); ob, fb, lb = meter(3.5, 0, TEAL)
        self.beat("The first crossing passed minus forty seven decibels into the other guide. | In a test on eight simulated chips, nine hundred and thirty one of ten thousand seven hundred and fifty two "
                  "numbers came out wrong. | A wider crossing passes minus sixty two decibels, | and the same test gives no wrong number.",
                  [RT(3, *lit(ca, 5)), early(FadeIn, xa, 0, .2), early(FadeIn, ta, 0, .2), early(FadeIn, da, .5, .8)], [oa, GrowFromEdge(fa, LEFT), la],
                  [RT(3, *lit(cb, 1.2)), early(FadeIn, xb, 0, .2), early(FadeIn, tb, 0, .2), early(FadeIn, db, .5, .8)], [ob, lb])

    # ------------------------------------------------------------------ entropy budget
    def budget(self):
        self.sec("The entropy budget")
        a = pill("10 mW of light in the guide (assumed)", MUTED, 24).move_to(P(-3.6, 2.6)); b = pill(r"178 $\mu$W on each diode", BLUE_, 24).move_to(P(-3.6, 1.45)); ar = arrow(a.get_bottom(), b.get_top())
        yb = -3.0; hs, ho = 3.3, 3.3-11.8*.12
        bs = bar(1.3, hs, P(-5.2, yb), TEAL, DOWN); bo = bar(1.3, ho, P(-2.7, yb), MUTED, DOWN)
        ls = T("shot noise", 22, TEAL).next_to(bs, DOWN, .12); lo = T("all other noise (assumed)", 22, MUTED).next_to(bo, DOWN, .12)
        dl = DashedLine(P(-4.55, yb+hs), P(-1.2, yb+hs), color=MUTED, stroke_width=1.5); dl2 = DashedLine(P(-2.05, yb+ho), P(-1.2, yb+ho), color=MUTED, stroke_width=1.5)
        da = DoubleArrow(P(-1.5, yb+ho), P(-1.5, yb+hs), color=INK, stroke_width=2, buff=0, tip_length=.15); dt = T("11.8 dB", 24).next_to(da, RIGHT, .12)
        x = .9; cells = VGroup(*[Rectangle(width=1.25, height=.5, stroke_color=MUTED, stroke_width=2).move_to(P(x+1.25*i, 1.9), LEFT) for i in range(4)]); fill = bar(1.25*3.27, .5, P(x, 1.9), TEAL, LEFT, .85)
        et = T("the attacker knows all but the shot noise", 22, MUTED).move_to(P(x, 2.65), LEFT); er = T(r"\textbf{3.27} of 4 bits per symbol remain", 28, TEAL).move_to(P(x, 1.2), LEFT)
        self.beat("Now the entropy mode, where the receivers see reference light only. Assume ten milliwatts in the guide. | Then one hundred and seventy eight microwatts reach each diode, "
                  "and shot noise exceeds all other noise by eleven point eight decibels. | Give the attacker everything except the shot noise: three point two seven of four bits per symbol remain.",
                  a, [GrowArrow(ar), b, GrowFromEdge(bs, DOWN), GrowFromEdge(bo, DOWN), ls, lo, early(FadeIn, VGroup(dl, dl2, da, dt), .5, 1)], [et, cells, GrowFromEdge(fill, LEFT), er])
        r1 = bar(math.log10(16000), .3, P(x, -.9), BLUE_); r2 = bar(math.log10(2.6), .3, P(x, -2.1), GOLD)
        q1 = T("optical part: 16 Gbit/s (frame rate assumed)", 24).next_to(r1, UP, .12, aligned_edge=LEFT); q2 = T("our control chip: 2.6 Mbit/s", 24).next_to(r2, UP, .12, aligned_edge=LEFT)
        q3 = T("bars on a logarithmic scale that starts at 1 Mbit/s", 18, MUTED).move_to(P(x, -2.75), LEFT)
        self.beat("With an assumed frame rate, the optical part could deliver sixteen gigabits per second. | Our control chip is far slower: two point six megabits per second.", [q1, GrowFromEdge(r1, LEFT)], [q2, GrowFromEdge(r2, LEFT), q3])
        self.wipe()
        O = P(-3.4, -.45); u = 1.0; ax, sc, rg = plane(O, u, 2.4); rg.set_stroke(width=2.5); z = cloud(220, 2.2, 40); sh = u*P(1.55, 1.0)
        dots = VGroup(*[Dot(O+u*P(p, q), radius=.04, color=TEAL, fill_opacity=.9) for p, q in z]).shift(sh)
        off = Arrow(O, O+sh, buff=0, color=CORAL, stroke_width=5, max_tip_length_to_length_ratio=.15)
        c1 = card("One effect was not expected", "The tap cannot switch the challenge off completely: it weakens it by 47 dB. A small constant field remains.", w=5.0, color=CORAL, bs=26).next_to(P(3.7, 2.9), DOWN, 0)
        c2 = card("Remedy", "subtract the running mean of each quadrature before the cells are decided", w=5.0, color=TEAL, bs=26).move_to(P(3.7, -2.0))
        self.beat("One effect was not expected. The tap cannot switch the challenge off completely: it weakens it by forty seven decibels. A small constant field remains and pushes every point to one side. | "
                  "So the running mean of each quadrature must be subtracted before the cells are decided.",
                  [ax, sc, rg, c1, RT(4, LaggedStart(*[FadeIn(d, scale=.3) for d in dots], lag_ratio=.01)), early(GrowArrow, off, .4, .8)],
                  [RT(3.5, dots.animate.shift(-sh), off.animate.put_start_and_end_on(O, O+sh*.02).set_opacity(0)), early(FadeIn, c2, 0, .3)])

    # ------------------------------------------------------------------ the package
    def package(self):
        self.sec("The package")
        pk = image("billiard_key_package.png", 7.5).move_to(P(3.35, 0)); s = 7.5/2013
        def R(x0, y0, x1, y1, c): return Rectangle(width=(x1-x0)*s, height=(y1-y0)*s, color=c, stroke_width=4).move_to(pk.get_center()+P(((x0+x1)/2-935.5)*s, (1006.5-(y0+y1)/2)*s))
        w1 = card("PROPOSED", "This package is a proposal. No such chip has been made.", w=5.2, color=CORAL).next_to(P(-3.6, 2.9), DOWN, 0)
        w2 = col(T(r"48 pins, 7 mm $\times$ 7 mm, three dies:", 26), T("photonic chip, laser, control chip", 26, GOLD), buff=.18).move_to(P(-3.6, -.6))
        w3 = col(T("a host needs seven signals:", 26), T("four wires of a serial port (SPI),", 26, TEAL), T("interrupt, reset and clock", 26, TEAL), buff=.18).move_to(P(-3.6, -2.5))
        dies = [R(727, 552, 1399, 1159, GOLD), R(543, 1083, 725, 1139, GOLD), R(717, 1213, 1266, 1442, GOLD)]
        pins = [R(101, 900, 318, 1350, TEAL), R(390, 1600, 440, 1825, TEAL), R(580, 1600, 630, 1825, TEAL)]
        self.beat("Finally, the package. This picture is a proposal: no such chip has been made. | Seven by seven millimetres and forty eight pins hold three dies: "
                  "the photonic chip, the laser and the control chip. | A host needs seven signals: four wires of a serial port, interrupt, reset and clock.",
                  [pk, w1], [w2, LaggedStart(*[Create(d) for d in dies], lag_ratio=.5)], [w3, FadeOut(VGroup(*dies)), LaggedStart(*[Create(p) for p in pins], lag_ratio=.4)])
