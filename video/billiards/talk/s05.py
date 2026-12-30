from common import *
import random

# ---------------- helpers of this part ----------------
W6 = [np.array([math.cos(-2*PI/3+k*PI/3), math.sin(-2*PI/3+k*PI/3)]) for k in range(6)]   # corners in the order of the paper's wave solver: arc length starts at the lower left corner
FEEDS = [k+.22 for k in range(6)]; READS = [k+.78 for k in range(6)]+[k+.40 for k in (0, 1, 3, 4)]   # the 16 ports of the paper (scripts/97_billiard_wave.jl), arc length in sides
def wallpt(s):
    """point and outward normal of the wall at arc length s (sides, counter-clockwise from the lower left corner), table coordinates"""
    i = int(s) % 6; f = s-int(s); th = -PI/2+i*PI/3; return W6[i]+f*(W6[(i+1) % 6]-W6[i]), np.array([math.cos(th), math.sin(th)])
def ticks(tb, ss, color, l=.24, w=6):
    """short ticks on the wall of Table tb at the arc lengths ss"""
    g = VGroup()
    for s in ss:
        P, n = wallpt(s); q = tb.p(*P); n3 = np.array([n[0], n[1], 0.0]); g.add(Line(q-.04*n3, q+l*n3, color=color, stroke_width=w))
    return g
def blend(F, x):
    """frame number x of the wave movie; between two stored frames the two are mixed (the frames are taken at equal phase, so this is a cross-fade)"""
    k = max(1, min(int(x), len(F)-2)); t = min(max(x-k, 0), 1); return (1-t)*F[k].astype(float)+t*F[k+1].astype(float)
def quick(m, f=6):
    """fade in during the first 1/f of a long animation"""
    return FadeIn(m, rate_func=squish_rate_func(smooth, 0, 1/f))
def cut(pts, L):
    """the first L units of path length of an orbit from trace()"""
    out = [pts[0]]; s = 0.0
    for a, b in zip(pts, pts[1:]):
        d = math.hypot(b[0]-a[0], b[1]-a[1])
        if s+d >= L: f = (L-s)/d; out.append((a[0]+f*(b[0]-a[0]), a[1]+f*(b[1]-a[1]), "e")); break
        out.append(b); s += d
    return out
def walk(n, l, seed, o):
    """n steps of length l in random directions from o"""
    rnd = random.Random(seed); P = [np.array(o, float)]
    for _ in range(n): th = rnd.uniform(0, TAU); P.append(P[-1]+l*np.array([math.cos(th), math.sin(th), 0.0]))
    return P
def arrows(P, color, w=2.5): return VGroup(*[Arrow(a, b, buff=0, color=color, stroke_width=w, max_tip_length_to_length_ratio=.3) for a, b in zip(P, P[1:])])
def blk(x0, x1, y0, y1, c, op=1.0): return Rectangle(width=x1-x0, height=y1-y0, stroke_width=0, fill_color=c, fill_opacity=op).move_to([(x0+x1)/2, (y0+y1)/2, 0])
def rows(g, n):
    """rows of a grid() with n columns as groups (the heading keeps its line)"""
    return [VGroup(*g[0:n+1])]+[VGroup(*g[i:i+n]) for i in range(n+1, len(g), n)]
def poly(pts, color, w=3):
    m = VMobject(color=color, stroke_width=w); m.set_points_as_corners([np.array(p, float) for p in pts]); return m
def semilog(xs, ys, dec, w, h, color, xl, yl, xr, nx=4):
    """log10(y) against x over `dec` decades below 1, with the x axis at the bottom (graph(logy=True) of common.py draws it at 10^0, the top).  Plot more with curve(g, xs, [g.f(y) for y in ys])"""
    g = graph(xs, [math.log10(y)+dec for y in ys], w=w, h=h, color=color, xl=xl, yl=yl, xr=xr, yr=(0, dec), nx=nx, ny=dec)
    for m in list(g.lab[nx+1:nx+dec+2]): g.lab.remove(m)
    for i in range(dec+1): g.lab.add(T("$10^{%d}$" % (i-dec), 22, MUTED).next_to(g.ax.c2p(xr[0], i), LEFT, .12))
    g.f = lambda y: math.log10(y)+dec; return g
OXIDE = "#243352"

class S05(Talk):
    num, title, sub = 5, "From rays to light", "what chaos leaves in a wave, and the cavity that holds it"
    def construct(self):
        self.opening('So far the billiard was a game of rays. But a chip holds light, and light is a wave. What is left of chaos in a wave? And how long does light stay in the cavity?')

        # ---------------------------------------------------------------- 1 linear
        self.sec("A linear wave has no Lyapunov exponent")
        tb = Table(a=2.3, r=.76, c=DOWN*.5)
        r1 = tb.orbit(-.2, -S3/2+1e-9, 1.2, 22, w=3); r2 = tb.orbit(-.2+1e-3, -S3/2+1e-9, 1.2, 22, color=CORAL, w=3)
        cap = T("two rays, 0.001 of a side apart", 24, MUTED).next_to(tb, DOWN, .3)
        self.beat('Recall two rays that start a hair apart. | After a few visits to the disc they are in different corners. That is the Lyapunov exponent.',
                  [tb, cap], RT(8, Create(r1, rate_func=linear), Create(r2, rate_func=linear)))
        self.play(VGroup(tb, r1, r2, cap).animate.shift(LEFT*4.1), run_time=.8)
        def wv(f, x0, x1, color): return poly([[x, 1.5+f(x-x0), 0] for x in np.linspace(x0, x1, 150)], color, 2.5)
        fin = lambda A, ph: (lambda s: .36*A*math.sin(9*s+ph))
        fout = lambda A, ph: (lambda s: A*(.2*math.sin(7*s+ph+1)+.17*math.sin(12.3*s+ph+2)+.12*math.sin(17.1*s+ph)))
        bx = box(T("linear cavity", 26), GOLD, buff=.3).move_to([2.75, 1.5, 0])
        i1, o1 = wv(fin(1, 0), -.9, 1.45, BLUE_), wv(fout(1, 0), 4.05, 6.5, BLUE_); i2, o2 = wv(fin(1.12, .25), -.9, 1.45, CORAL), wv(fout(1.12, .25), 4.05, 6.5, CORAL)
        eq = row(M(r"a\;\longmapsto\;Ha", size=38), M(r"a+\delta\;\longmapsto\;Ha+H\delta", size=38), buff=1.0).move_to([2.75, -.3, 0])
        no = card("No Lyapunov exponent", "chaos belongs to the rays, and rays are the limit of short waves", w=5.6, color=CORAL, bs=26).move_to([2.75, -2.1, 0])
        self.beat("Light obeys Maxwell's equations, and in this cavity they are linear. | A small change of the input adds only its own small response to the output. | So a linear cavity "
                  'has no Lyapunov exponent. Chaos belongs to the rays, the limit of short waves.',
                  [quick(bx, 4), RT(3.5, Create(i1, rate_func=linear), Create(o1, rate_func=linear))], [quick(eq, 4), RT(3.5, Create(i2, rate_func=linear), Create(o2, rate_func=linear))], no)

        # ---------------------------------------------------------------- 2 three traces
        self.sec("Three traces of chaos")
        X = [-4.5, 0, 4.5]; xs = np.linspace(-1.5, 1.5, 40); wd = lambda s: .03*math.exp(1.15*(s+1.5))
        beam = Polygon(*[[X[0]+s, 1.6+wd(s), 0] for s in xs], *[[X[0]+s, 1.6-wd(s), 0] for s in xs[::-1]], stroke_width=0, fill_color=BLUE_, fill_opacity=.4)
        ray = Line([X[0]-1.5, 1.6, 0], [X[0]+1.5, 1.6, 0], color=INK, stroke_width=2)
        rnd = random.Random(4); sp = [math.sqrt(-4/PI*math.log(1-rnd.random())) for _ in range(13)]; pos = np.cumsum([0]+sp); pos = -1.5+3*pos/pos[-1]      # spacings drawn from the Wigner law
        lev = VGroup(*[Line([X[1]+p, 1.0, 0], [X[1]+p, 2.2, 0], color=GOLD, stroke_width=3) for p in pos])
        P = walk(7, .5, 8, [X[2]-.85, 1.1, 0]); ph = arrows(P, BLUE_, 3.5); res = Arrow(P[0], P[-1], buff=0, color=GOLD, stroke_width=5, max_tip_length_to_length_ratio=.15)
        cs = [card("1. Beams spread", "a beam follows its ray only for a while", w=3.4, color=BLUE_, hs=28, bs=26), card("2. Resonances repel", "like the eigenvalues of random matrices", w=3.4, color=GOLD, hs=28, bs=26),
              card("3. Speckle", "many waves of random phase add at every point", w=3.4, color=TEAL, hs=28, bs=26)]
        for c, x in zip(cs, X): c.move_to([x, 0, 0]).align_to([0, .2, 0], UP)
        fr = SurroundingRectangle(cs[2], color=TEAL, buff=.13, stroke_width=4); use = pill("the chip uses this one", TEAL, 26).next_to(cs[2], DOWN, .4)
        self.beat('Still, chaos leaves three traces in the wave. | First, a beam follows its ray only for a while. Every collision stretches it, until it is as wide as the cavity. | Second, '
                  'the resonances repel each other, like the eigenvalues of random matrices. This was shown on a Sinai billiard in nineteen eighty-four. | Third, the field at any point is a '
                  'sum of many waves with random phases: speckle. | The chip uses the third.',
                  None, [quick(ray, 4), quick(cs[0], 4), RT(4, GrowFromEdge(beam, LEFT))], [quick(cs[1], 4), RT(4, LaggedStart(*[Create(l) for l in lev], lag_ratio=.3))],
                  [quick(cs[2], 4), RT(4, LaggedStart(*[GrowArrow(a) for a in ph], GrowArrow(res), lag_ratio=.6))], [Create(fr), use])
        self.wipe()
        x0, y0, sc = -5.9, -2.5, 2.9
        base = Line([x0-.2, y0, 0], [x0+5.7, y0, 0], color=MUTED, stroke_width=2)
        bars = VGroup(*[Rectangle(width=.46, height=sc*math.exp(.547*k)/59.7, stroke_width=0, fill_color=BLUE_ if k < 8 else CORAL, fill_opacity=.9).move_to([x0+.3+.62*k, y0, 0], DOWN) for k in range(9)])
        nums = VGroup(*[T(str(k), 22, MUTED).move_to([x0+.3+.62*k, y0-.3, 0]) for k in range(9)]); xl = T("collisions", 24).move_to([x0+2.8, y0-.8, 0])
        full = DashedLine([x0-.2, y0+sc, 0], [x0+5.7, y0+sc, 0], color=GOLD, stroke_width=2.5); fl = T("width of the cavity", 24, GOLD).next_to(full, UP, .1).align_to(full, LEFT)
        ttl = T("width of a beam after each collision", 26).move_to([x0+2.75, 2.3, 0])
        fm = M(r"\frac{\ln(a\,n/\lambda_0)}{\lambda_c}=\frac{\ln 59.7}{0.547}\approx 7.5", size=40).move_to([3.5, 1.5, 0])
        nt = col(T(r"side $a=30\um$, effective index $n=1.872$, wavelength $\lambda_0=940$ nm: the side is 59.7 wavelengths long", 24, MUTED, w=5.6),
                 T(r"$\lambda_c=0.547$: Lyapunov exponent per collision", 24, MUTED, w=5.6), buff=.25).move_to([3.5, -.2, 0])
        need = box(T("a beam needs 7.5 collisions to spread over the cavity", 28, w=5.2), TEAL).move_to([3.5, -2.2, 0])
        self.beat('How long is a while? Take a beam one wavelength wide. Our side is sixty wavelengths long. | Every collision stretches the width by the same factor. | It fills the cavity '
                  'after the logarithm of sixty, divided by the Lyapunov exponent per collision: | seven and a half collisions. The light must last at least that long.',
                  [base, nums, xl, full, fl, ttl], RT(5, LaggedStart(*[GrowFromEdge(b, DOWN) for b in bars], lag_ratio=.5)), [fm, nt], need)

        # ---------------------------------------------------------------- 3 cavity
        self.sec("The cavity")
        ox = Rectangle(width=11.8, height=3.8, stroke_color=MUTED, stroke_width=1.5, fill_color=OXIDE, fill_opacity=1).move_to([0, -.4, 0])
        film = VGroup(blk(-4.6, -1.7, -.75, -.05, TEAL, .8), blk(1.7, 4.6, -.75, -.05, TEAL, .8))
        cu = VGroup(blk(-5.4, -4.6, -1.17, .37, GOLD), blk(-1.7, 1.7, -1.17, .37, GOLD), blk(4.6, 5.4, -1.17, .37, GOLD))
        lo = VGroup(T("oxide", 24, MUTED).move_to([-3.15, 1.05, 0]), T("oxide", 24, MUTED).move_to([-3.15, -1.85, 0]))
        ln = VGroup(T(r"silicon nitride film, $0.5\um$ thick", 24).move_to([3.15, -1.75, 0]), Line([3.15, -1.5, 0], [3.15, -.8, 0], color=INK, stroke_width=1.5))
        lc = VGroup(T("copper wall", 24, GOLD).move_to([-5.0, 1.85, 0]), T("copper disc", 24, BG).move_to([0, -.4, 0]), T("copper wall", 24, GOLD).move_to([5.0, 1.85, 0]))
        sca = T("heights to scale, widths not", 22, MUTED).move_to([0, -2.75, 0])
        d1, d2 = Dot([-4.5, -.4, 0], radius=.1, color=INK), Dot([1.8, -.4, 0], radius=.1, color=INK)
        p1 = poly([[-4.5, -.4, 0], [-1.8, -.4, 0]]*3+[[-4.5, -.4, 0]], INK); p2 = poly([[1.8, -.4, 0], [4.5, -.4, 0]]*3+[[1.8, -.4, 0]], INK)
        mode = poly([[2.25+.95*math.exp(-((y+.4)/.36)**2), y, 0] for y in np.linspace(-1.5, .7, 80)], INK, 3)
        ov = VGroup(DoubleArrow([4.3, -.05, 0], [4.3, .37, 0], buff=0, color=INK, stroke_width=2, tip_length=.12), T(r"at least $0.3\um$", 22).move_to([3.3, .62, 0]))
        self.beat('Now the cavity, in cross-section. The light is held in a film of silicon nitride, half a micrometre thick, between oxide. | The walls are vertical mirrors of copper, '
                  'around the hexagon and around the disc. | The copper is taller than the film, by at least zero point three micrometres, because part of the light travels in the oxide.',
                  [ox, film, lo, ln, sca], [quick(cu, 8), quick(lc, 8), RT(8, MoveAlongPath(d1, p1, rate_func=linear), MoveAlongPath(d2, p2, rate_func=linear))], [RT(2.5, Create(mode)), ov])
        self.wipe()
        tb = Table(a=2.6, r=.76, c=LEFT*3.5+DOWN*.15); fd = ticks(tb, FEEDS, BLUE_); rd = ticks(tb, READS, LIME)
        da = T(r"side $30\um$, radius of the disc $22.8\um$", 24).next_to(tb, DOWN, .5)
        h16 = T(r"16 openings, each $1\um$ wide", 28).move_to([3.5, 2.2, 0])
        lg1 = row(Line(ORIGIN, RIGHT*.4, color=BLUE_, stroke_width=6), T("6 feeds: light enters, one near each corner", 26, w=4.8), buff=.25)
        lg2 = row(Line(ORIGIN, RIGHT*.4, color=LIME, stroke_width=6), T("10 readings: light leaves towards the detectors", 26, w=4.8), buff=.25)
        VGroup(lg1, lg2).arrange(DOWN, buff=.35, aligned_edge=LEFT).move_to([3.5, .8, 0])
        wl = card("Light of 940 nm", "about half a micrometre in the film; the side is 60 wavelengths long; silicon photodiodes absorb it", w=5.4, color=TEAL, bs=26).move_to([3.5, -1.7, 0])
        self.beat('From above it is the table we know: a side of thirty micrometres, a disc of radius twenty-two point eight. | Sixteen openings of one micrometre are cut into the outer '
                  'wall. Six are feeds, one near each corner. | Ten are readings, where light leaves towards the detectors.',
                  [tb, da], [h16, lg1, RT(2, LaggedStart(*[Create(t) for t in fd], lag_ratio=.4))], [lg2, wl, RT(2, LaggedStart(*[Create(t) for t in rd], lag_ratio=.3))])

        # ---------------------------------------------------------------- 4 why metal
        self.sec("Why the walls are metal")
        P = np.array([-3.0, -.2, 0]); L = 2.4
        fR = blk(-6.3, -3.0, -2.6, 2.2, TEAL, .22); oR = blk(-3.0, -.8, -2.6, 2.2, OXIDE); wall = Line([-3, -2.6, 0], [-3, 2.2, 0], color=INK, stroke_width=3)
        nrm = DashedLine([-5.7, -.2, 0], [-.9, -.2, 0], color=MUTED, stroke_width=1.5); lf = T("film", 24, TEAL).move_to([-4.65, -2.95, 0]); lx = T("oxide", 24, MUTED).move_to([-1.9, -2.95, 0])
        th = T(r"$\theta$", 28).move_to(P+np.array([-1.35, -.2, 0]))
        def inc(a): t = a*DEGREES; return Line(P+L*np.array([-math.cos(t), -math.sin(t), 0]), P, color=BLUE_, stroke_width=3)
        def refl(a): t = a*DEGREES; return Arrow(P, P+L*np.array([-math.cos(t), math.sin(t), 0]), buff=0, color=TEAL, stroke_width=3, max_tip_length_to_length_ratio=.07)
        def tran(a): t = math.asin(min(1, math.sin(a*DEGREES)/.775)); return Arrow(P, P+1.8*np.array([math.cos(t), math.sin(t), 0]), buff=0, color=CORAL, stroke_width=3, max_tip_length_to_length_ratio=.09)
        flat = [Succession(Create(inc(a), rate_func=linear), GrowArrow(refl(a))) for a in (62, 77)]; steep = [Succession(Create(inc(a), rate_func=linear), GrowArrow(tran(a))) for a in (12, 30, 45)]
        b1a, b1b = blk(.6, 5.1, .95, 1.45, CORAL, .9), blk(5.1, 6.4, .95, 1.45, TEAL, .9); t0 = T(r"$p=\sin\theta$: every value equally likely", 26).move_to([3.5, 2.6, 0])
        hd1 = T("oxide wall", 26, CORAL).next_to(b1a, UP, .15).align_to(b1a, LEFT); la = T("leaks into the oxide", 24, BG).move_to(b1a); lb = T("kept", 24, BG).move_to(b1b)
        e0 = T("0", 22, MUTED).next_to(b1a, DOWN, .12).align_to(b1a, LEFT); e1 = T("1", 22, MUTED).next_to(b1b, DOWN, .12).align_to(b1b, RIGHT); ec = T(r"$n_{\rm ox}/n$", 22, MUTED).next_to([5.1, .95, 0], DOWN, .12)
        loss = T(r"73\% of the light lost at every hit", 28, CORAL).move_to([3.5, -.1, 0])
        b2 = blk(.6, 6.4, -1.75, -1.25, TEAL, .9); hd2 = T("copper wall", 26, GOLD).next_to(b2, UP, .15).align_to(b2, LEFT); l2 = T("reflects at every angle", 24, BG).move_to(b2)
        self.beat('Why copper? The film could simply end, with oxide outside. Light at a flat angle is then reflected completely. | But steeper light passes into the oxide. | In a chaotic '
                  'cavity every sine of the angle is equally likely, so an oxide wall would lose seventy-three percent of the light at every hit. | A metal reflects at all angles.',
                  [quick(VGroup(fR, oR, wall, nrm, lf, lx, th), 5), RT(4, LaggedStart(*flat, lag_ratio=.5))], RT(3, LaggedStart(*steep, lag_ratio=.4)), [t0, hd1, b1a, b1b, la, lb, e0, e1, ec, loss], [hd2, b2, l2])

        # ---------------------------------------------------------------- 5 lifetime
        self.sec("How long the light lives")
        fm = M(r"N_c=\frac{1}{(1-\bar R)+w/|\partial Q|}", size=40).move_to([-3.6, 2.0, 0])
        k1 = row(Square(.28, stroke_width=0, fill_color=GOLD, fill_opacity=1), T(r"copper: $1-\bar R=1-0.965=3.5\%$", 26), buff=.25)
        k2 = row(Square(.28, stroke_width=0, fill_color=BLUE_, fill_opacity=1), T(r"openings: $w/|\partial Q|=16\um/323\um=5\%$", 26), buff=.25)
        VGroup(k1, k2).arrange(DOWN, buff=.3, aligned_edge=LEFT).move_to([-3.6, .4, 0])
        res = box(T(r"about 12 collisions $=0.58$ ps", 32), GOLD).move_to([-3.6, -1.4, 0]); n59 = T(r"59\% leaves through the openings", 26, MUTED).next_to(res, DOWN, .3)
        x0, y0 = .9, -2.2
        base = Line([x0-.3, y0, 0], [x0+5.8, y0, 0], color=MUTED, stroke_width=2)
        bars = VGroup(*[Rectangle(width=.25, height=3.0*.9155**k, stroke_width=0, fill_color=GOLD if k < 12 else MUTED, fill_opacity=.9).move_to([x0+.34*k, y0, 0], DOWN) for k in range(17)])
        nums = VGroup(*[T(str(k), 22, GOLD if k == 12 else MUTED).move_to([x0+.34*k, y0-.3, 0]) for k in (0, 4, 8, 12, 16)]); xl = T("collisions", 24).move_to([x0+2.75, y0-.8, 0])
        ttl = T("light left after each collision", 26).move_to([x0+2.75, 1.5, 0])
        el = DashedLine([x0-.3, y0+3.0/math.e, 0], [x0+5.8, y0+3.0/math.e, 0], color=MUTED, stroke_width=2); et = T("$1/e$", 22, MUTED).next_to(el, UP, .08).align_to(el, RIGHT)
        self.beat("How long does the light stay? At every collision a little is lost. By Fresnel's formula, copper reflects ninety-six and a half percent on average. | The sixteen openings "
                  'take sixteen micrometres out of a boundary of three hundred and twenty-three: another five percent. | So the light lasts for about twelve collisions, or zero point five '
                  'eight picoseconds.',
                  [fm, k1, VGroup(base, nums, xl, ttl, el, et)], [quick(k2, 5), RT(5, LaggedStart(*[GrowFromEdge(b, DOWN) for b in bars], lag_ratio=.3))], [res, n59])
        self.wipe()
        d = dat("p05_walls.dat")
        g = graph(d["deg"], d["fresnel"], w=5.4, h=3.4, color=MUTED, xl="angle to the normal (degrees)", yl="reflectance", xr=(0, 90), yr=(0, 1), nx=6, ny=5).move_to([-3.3, -.5, 0])
        wd3 = curve(g, d["deg"], d["wall"], TEAL, dots=True); dip = Dot(g.ax.c2p(65.5, .21), radius=.08, color=CORAL); dl = T(r"0.2 near $66^\circ$", 24, CORAL).next_to(dip, LEFT, .15)
        l1 = T("Fresnel's formula", 22, MUTED).move_to(g.ax.c2p(20, .66)); l2 = T("film mode at a copper wall", 22, TEAL).move_to(g.ax.c2p(28, .5))
        gr = grid([["reflectance", "Fresnel", "film mode"], ["normal incidence", "0.955", "0.944"], [r"near $66^\circ$", "0.98", "0.2"], ["average over directions", "0.965", "0.93"]], size=24).move_to([3.5, 1.2, 0])
        R = rows(gr, 3); R[2][2].set_color(CORAL); R[3][2].set_color(TEAL)
        nt = T(r"part of the film mode runs in the oxide; near $66^\circ$ the light couples to a wave bound to the copper", 24, MUTED, w=5.6).move_to([3.5, -1.7, 0])
        self.beat("But Fresnel's formula treats the light as a plane wave. In truth, part of it runs in the oxide. | At normal incidence, zero point nine four four of the power returns to "
                  'the film, not zero point nine five five. | Near sixty-six degrees the light couples to a wave bound to the copper, and the reflectance falls to zero point two. | On '
                  'average the walls reflect zero point nine three, not zero point nine six five.',
                  [g, l1], [wd3, l2, R[0], R[1]], [dip, dl, R[2], nt], R[3])
        self.wipe()
        x0, sc = -1.6, .5; ys = [1.6, .4, -.8]
        dd = [("simple estimate with Fresnel's formula", 12, MUTED, "12 collisions"), (r"walls in three dimensions, film of $0.5\um$", 8, TEAL, "about 8"), (r"first design, film of $0.3\um$", 6, CORAL, "about 6")]
        lab = [T(t, 26, w=4.3).move_to([-4.2, y, 0]) for (t, n, c, v), y in zip(dd, ys)]; br = [blk(x0, x0+sc*n, y-.28, y+.28, c, .9) for (t, n, c, v), y in zip(dd, ys)]
        val = [T(v, 26, BG).move_to(b.get_left()+RIGHT*.2, LEFT) for (t, n, c, v), b in zip(dd, br)]
        need = DashedLine([x0+sc*7.5, -1.4, 0], [x0+sc*7.5, 2.3, 0], color=GOLD, stroke_width=3); nl = T("a beam needs 7.5", 26, GOLD).next_to(need, UP, .12)
        cd = card("In the chip", "no orbit that never repeats: one pulse of light gives one speckle pattern", w=11.5, color=CORAL, bs=28).move_to([0, -2.85, 0])
        self.beat('So the light lasts for about eight collisions, not twelve. | A beam needs seven and a half to spread. Just enough. | The first design, with a film of zero point three '
                  'micrometres, gave about six: too few. | And so the orbit that never repeats does not exist in the chip. One pulse of light gives one speckle pattern, and then it is gone.',
                  [quick(VGroup(lab[0], lab[1]), 4), RT(3, Succession(GrowFromEdge(br[0], LEFT), FadeIn(val[0]), GrowFromEdge(br[1], LEFT), FadeIn(val[1])))], [Create(need), nl],
                  [lab[2], GrowFromEdge(br[2], LEFT), val[2]], cd)

        # ---------------------------------------------------------------- 6 solver
        self.sec("The wave solver and its checks")
        hd = T(r"\textbf{Wave equation in two dimensions}", 28, GOLD)
        ls = [T(t, 24, w=5.2) for t in ("field normal to the chip, effective index 1.872", "finite differences in time, fourth order in space", "walls cut where they lie, no staircases",
                                        "copper as a surface impedance; each opening absorbs")]
        left = col(hd, *ls, buff=.25).move_to([-3.9, 1.1, 0])
        c0 = np.array([-5.6, -2.9, 0]); hh = .4; gl = VGroup(*[Line(c0+[i*hh, 0, 0], c0+[i*hh, 4*hh, 0], color=MUTED, stroke_width=1) for i in range(9)], *[Line(c0+[0, j*hh, 0], c0+[8*hh, j*hh, 0], color=MUTED, stroke_width=1) for j in range(5)])
        wa, wb = c0+[1.15, 0, 0], c0+[1.15+4*hh/S3, 4*hh, 0]; wl = Line(wa, wb, color=GOLD, stroke_width=4)
        cuts = VGroup(*[Dot(wa+(wb-wa)*j/4, radius=.055, color=TEAL) for j in range(5)], *[Dot(wa+(wb-wa)*(i*hh-1.15)/(4*hh/S3), radius=.055, color=TEAL) for i in (3, 4, 5)])
        cl = T("grid lines end on the wall", 22, TEAL).move_to(c0+[1.6, -.4, 0])
        lim = box(T("not in the model: the third dimension, rough walls, dispersion", 24, w=5.6), CORAL).move_to([3.6, -2.6, 0])
        gr = grid([["Check", "Result"], ["triangle, exact levels", r"error at most $1.5\times10^{-4}$"], ["hexagon, lowest level", "2.674946, as known"], ["copper wall, Fresnel", "within 0.006"],
                   ["energy, perfect mirrors", r"constant to $3\times10^{-14}$"], ["two ports exchanged", r"equal to $10^{-11}$"]], size=24).move_to([3.6, .9, 0]); R = rows(gr, 2)
        self.beat('To see the light itself, the paper solves the wave equation in the plane of the cavity: a simulation in two dimensions. The third dimension and rough walls are left out. '
                  '| The walls are cut where they lie, not as staircases. | A solver must be checked. For a triangle with known resonances, the error is at most one point five parts in ten '
                  "thousand. | The lowest resonance of the hexagon agrees to seven digits. | A copper wall agrees with Fresnel's formula within zero point zero zero six. | Energy is "
                  'conserved, and exchanged ports agree.',
                  [hd, ls[0], ls[1], lim], [ls[2], ls[3], gl, wl, cuts, cl], [R[0], R[1]], R[2], R[3], [R[4], R[5]])

        # ---------------------------------------------------------------- 7 movie
        self.sec("Light in the cavity")
        F = movie(); k = ValueTracker(1); h = 5.6; c = LEFT*3.3+DOWN*.35
        tb = Table(a=h/S3, r=.76, c=c, w=2.5); tb.poly.set_fill(opacity=0); tb.disc.set_fill(opacity=0)
        f1 = ticks(tb, FEEDS[:1], INK, l=.3, w=7); fo = ticks(tb, FEEDS[1:], BLUE_, l=.2, w=5); ro = ticks(tb, READS, LIME, l=.2, w=5); fl = T("feed 1", 24).next_to(f1, DOWN, .08)
        over = VGroup(tb, fo, ro, f1, fl).set_z_index(3)
        im0 = fieldimg(F[1], F[0], h=h).move_to(c)
        ax0, ax1, ay = 1.2, 6.2, 2.35
        pax = Line([ax0, ay, 0], [ax1, ay, 0], color=MUTED, stroke_width=3); ptk = VGroup(*[Line([ax0+(ax1-ax0)*v/7.5, ay-.1, 0], [ax0+(ax1-ax0)*v/7.5, ay+.1, 0], color=MUTED, stroke_width=2) for v in (0, 2.5, 5, 7.5)])
        pnm = VGroup(*[T("%g" % v, 22, MUTED).move_to([ax0+(ax1-ax0)*v/7.5, ay-.38, 0]) for v in (0, 2.5, 5, 7.5)]); ptt = T("path travelled, in side lengths; one frame every 3 periods of the light", 22, w=5.0).move_to([(ax0+ax1)/2, ay+.62, 0])
        pbar = always_redraw(lambda: Line([ax0, ay, 0], [ax0+(ax1-ax0)*max(k.get_value(), 1.01)/150, ay, 0], color=GOLD, stroke_width=9))
        key = VGroup(*[blk(ax0+1.2+.55*i, ax0+1.75+.55*i, 1.0, 1.25, q) for i, q in enumerate(("#1F4F9A", "#6FA8FF", "#F2B84B", "#FFFFFF"))])
        kl = VGroup(T("weak", 22, MUTED).next_to(key, LEFT, .2), T("strong field", 22, MUTED).next_to(key, RIGHT, .2))
        caps = col(*[T(t, 24, w=5.4) for t in ("light of 940 nm enters at feed 1", "the disc throws the beam into the corner", "around the disc, through the necks",
                                                 "everywhere, but not evenly: the corner beside the feed stays brightest")], buff=.3).move_to([3.7, -.8, 0])
        sim = box(T("a simulation in two dimensions, not a measurement", 24, w=5.4), CORAL).move_to([3.7, -3.05, 0])
        self.play(FadeIn(im0), FadeIn(over), FadeIn(VGroup(pax, ptk, pnm, ptt, key, kl)), run_time=.6)
        im = always_redraw(lambda: fieldimg(blend(F, k.get_value()), F[0], h=h).move_to(c)); self.remove(im0); self.add(im, pbar)
        def mv(a, b): return UpdateFromAlphaFunc(k, lambda m, al: m.set_value(a+(b-a)*al), rate_func=linear)      # several k.animate builders made in advance would share one target
        self.beat('Here is that solver at work. Continuous light of nine hundred and forty nanometres enters at feed one, on the lower wall. | The beam fans out, meets the disc, and is '
                  'thrown into the corner on the left. | From there it works its way around the disc, through the narrow necks. | After seven and a half side lengths of travel, light has '
                  'reached every part of the cavity. But not evenly: the corner beside the feed stays the brightest. | The fine net of bright and dark is speckle. And this is a simulation '
                  'in two dimensions, not a measurement.',
                  [quick(caps[0], 8), RT(99, mv(1, 10))], [quick(caps[1], 5), RT(99, mv(10, 32))], [quick(caps[2], 5), RT(99, mv(32, 78))], [quick(caps[3], 8), RT(99, mv(78, 150))], sim, tail=1.2)
        im1 = fieldimg(F[-1], F[0], h=h).move_to(c); self.remove(im, pbar); self.add(im1, Line([ax0, ay, 0], [ax1, ay, 0], color=GOLD, stroke_width=9))

        # ---------------------------------------------------------------- 8 rays against waves
        self.sec("Rays against waves")
        d = dat("billiards_raywave.dat")
        g = graph(d["t"], d["rB"], w=5.4, h=3.4, color=BLUE_, xl="path length (sides)", yl="distance from the wave (sides)", xr=(0, 2.5), yr=(0, .6), nx=5, ny=6).move_to([-3.2, -.5, 0])
        cA, cD = curve(g, d["t"], d["rA"], VIO, sw=2), curve(g, d["t"], d["rD"], LIME, sw=2); cb = DashedVMobject(curve(g, d["t"], d["bB"], TEAL, sw=4), num_dashes=30)
        lg = col(T("single ray, twice the wavelength", 22, VIO), T("single ray, 940 nm", 22, BLUE_), T("single ray, a quarter of it", 22, LIME), buff=.14).move_to(g.ax.c2p(.08, .59), UL)
        lb = T("bundle, 940 nm", 22, TEAL).move_to(g.ax.c2p(1.9, .08))
        tb = Table(a=2.1, r=.76, c=RIGHT*3.9+DOWN*.6); st = (-.78, -.25, -.5); rnd = random.Random(3)
        one = tb.path(cut(trace(*st, 40), 2.5), w=4).set_z_index(2)
        bun = VGroup(*[tb.path(cut(trace(st[0]-q*math.sin(st[2]), st[1]+q*math.cos(st[2]), st[2]+da, 40), 2.5), color=TEAL, w=1.5, op=.75) for q, da in [(rnd.gauss(0, .02), rnd.gauss(0, .07)) for _ in range(14)]])
        cp = col(T("one ray", 24, BLUE_), T("a bundle with the spread of the beam", 24, TEAL), buff=.14, edge=ORIGIN).next_to(tb, DOWN, .25)
        fin = box(T("the ray results hold for light as statements about bundles", 24, w=4.6), TEAL).move_to([3.9, 2.45, 0])
        self.beat('Does the wave follow the rays? The paper sends a short pulse along a ray, and measures how far its centre strays. | At nine hundred and forty nanometres the wave has left '
                  'its ray after one point four six side lengths. | A shorter wave holds on a little longer. | Now take a bundle of twenty thousand rays with the spread of the beam. The '
                  'wave stays with the bundle: their distance never exceeds zero point one six of a side. | So the ray results hold for light as statements about bundles, not single orbits.',
                  [g[0], g[2], tb], [lg[1], cp[0], RT(4, Create(g[1], rate_func=linear), Create(one, rate_func=linear))], [lg[0], lg[2], RT(3, Create(cA, rate_func=linear), Create(cD, rate_func=linear))],
                  [quick(lb, 6), quick(cp[1], 6), RT(7, Create(cb, rate_func=linear), *[Create(b, rate_func=linear) for b in bun])], fin)

        # ---------------------------------------------------------------- 9 resonances
        self.sec("Resonances that repel")
        Lv = dat("billiards_levels.dat"); xs = [i*.05 for i in range(81)]
        g = graph(xs, [PI/2*x*math.exp(-PI*x*x/4) for x in xs], w=5.6, h=3.5, color=INK, xl="gap between neighbours (mean gap = 1)", yl="density", xr=(0, 4), yr=(0, 1), nx=4, ny=5).move_to([-3.2, -.5, 0])
        p76, p40, p0 = [curve(g, Lv["s"], Lv[n], c, dots=True) for n, c in (("h76", GOLD), ("h40", BLUE_), ("h0", CORAL))]; poi = DashedVMobject(curve(g, xs, [math.exp(-x) for x in xs], MUTED, sw=2), num_dashes=40)
        lg = col(T("Wigner law", 22, INK), T(r"disc $0.76\,a$", 22, GOLD), T(r"disc $0.40\,a$ (poster)", 22, BLUE_), T("no disc", 22, CORAL), T("independent levels", 22, MUTED), buff=.14).move_to(g.ax.c2p(2.3, .98), UL)
        n699 = T("699 resonances of the closed cavity, one symmetry class", 24, MUTED, w=5.4).move_to([3.6, 2.3, 0])
        gr = grid([["neighbouring gaps", "mean ratio"], [r"disc $0.76\,a$", "0.504"], [r"disc $0.40\,a$", "0.528"], ["random matrices", "0.531"], ["independent levels", "0.386"]], size=26).move_to([3.6, .1, 0]); R = rows(gr, 2)
        low = T("0.504 is about 2.7 standard errors low; the paper has not tested why", 22, MUTED, w=5.2).move_to([3.6, -2.4, 0])
        self.beat('The second trace: resonances that repel. Take six hundred and ninety-nine resonances of the closed cavity, and the gaps between neighbours. | With the disc, small gaps '
                  'are rare: the gaps follow the Wigner law of random matrices. | Without the disc the law is rejected. | The mean ratio of neighbouring gaps is zero point five zero four '
                  'for our disc, against zero point five three one for random matrices.',
                  [g[0], g[2], n699, RT(2.5, Create(g[1])), lg[0]], [RT(2.5, LaggedStart(*[FadeIn(q, scale=2) for q in list(p76)+list(p40)], lag_ratio=.1)), lg[1], lg[2]], [p0, lg[3], Create(poi), lg[4]], [*R, low])

        # ---------------------------------------------------------------- 10 speckle
        self.sec("Speckle: the trace the chip uses")
        O = np.array([-3.7, -.4, 0]); axs = VGroup(Line(O+LEFT*2.3, O+RIGHT*2.3, color=MUTED, stroke_width=1.5), Line(O+DOWN*2.2, O+UP*2.2, color=MUTED, stroke_width=1.5))
        P = walk(12, .36, 31, O); ph = arrows(P, BLUE_, 3.5).set_z_index(1); res = Arrow(O, P[-1], buff=0, color=GOLD, stroke_width=5, max_tip_length_to_length_ratio=.15).set_z_index(2)
        ends = [walk(12, .36, 100+i, O)[-1] for i in range(170)]; cloud = VGroup(*[Dot(e, radius=.045, color=TEAL, fill_opacity=.6) for e in ends if abs(e[0]-O[0]) < 2.25 and abs(e[1]-O[1]) < 2.1])
        sk = T("sketch: each dot is a sum of twelve waves with random phases", 22, MUTED).move_to([-3.7, -3.0, 0])
        sp = dat("billiards_speckle.dat"); xs = [i*.1 for i in range(41)]
        g = semilog(xs, [math.exp(-x) for x in xs], 2, 4.6, 3.0, INK, "intensity over its mean", "density", (0, 4)).move_to([3.7, -1.0, 0])
        pts = curve(g, sp["I"], [g.f(y) for y in sp["p"]], GOLD, dots=True); lg = col(T("exponential law", 22, INK), T("simulated cavity", 22, GOLD), buff=.14).move_to(g.ax.c2p(2.2, 1.95), UL)
        s1 = T(r"contrast $1.18\pm0.38$ \quad (exponential law: 1)", 26).move_to([3.7, 2.55, 0])
        s2 = T("exponential law accepted for 59 of 60 pairs, uniform phase for 60 of 60", 24, MUTED, w=5.6).move_to([3.7, 1.65, 0])
        self.beat('The third trace is the one the chip uses. At a reading, many waves arrive over many paths, each with its own phase. | Their sum is a complex Gaussian number: its '
                  'intensity follows an exponential law. | The simulated cavity agrees: over the sixty pairs of feed and reading, the contrast is one point one eight, where the exponential '
                  'law gives one.',
                  [quick(axs, 6), RT(5, LaggedStart(*[GrowArrow(a) for a in ph], GrowArrow(res), lag_ratio=.6))], [quick(sk, 6), RT(6, LaggedStart(*[FadeIn(q, scale=2) for q in cloud], lag_ratio=.05))],
                  [g, lg[0], pts, lg[1], s1, s2])

        # ---------------------------------------------------------------- 11 pumping
        self.sec("Pumping")
        xa, xb, ya = -6.3, -.7, -.5; tt = np.linspace(0, 1, 500)
        axl = Line([xa, ya, 0], [xb, ya, 0], color=MUTED, stroke_width=2); tl = T("time", 22, MUTED).next_to(axl, RIGHT, .12)
        v = poly([[xa+(xb-xa)*t, ya+1.55*math.exp(-3.4*t)*math.cos(TAU*7*t), 0] for t in tt], BLUE_, 3); u = poly([[xa+(xb-xa)*t, ya+1.55*math.exp(-1.1*t)*math.cos(TAU*7*t), 0] for t in tt], GOLD, 3)
        zs = VGroup(*[Dot([xa+(xb-xa)*(2*j+1)/28, ya, 0], radius=.05, color=TEAL) for j in range(14)])
        lv = T("without gain: $v$", 24, BLUE_).move_to([-5.0, 1.75, 0]); lu = T("with gain: $u$", 24, GOLD).move_to([-2.4, 1.75, 0]); zc = T("the same zero crossings: every phase is kept", 24, TEAL).move_to([-3.5, -2.7, 0])
        qu = T("Can gain raise the amplitude and keep angle and phase?", 28, w=5.4).move_to([3.6, 2.3, 0])
        eq = M(r"u(\mathbf r,t)=e^{gt/2}\,v(\mathbf r,t)", size=44).move_to([3.6, .7, 0]); gn = T("$g$: power gain per unit length, uniform, below saturation", 22, MUTED, w=5.2).next_to(eq, DOWN, .35)
        ag = box(T(r"simulation: agreement to 0.1\%", 28), TEAL).move_to([3.6, -2.0, 0])
        self.beat('Can gain raise the amplitude and keep angle and phase? | For uniform gain below saturation, yes. If v solves the wave equation without gain, then v times the exponential '
                  'of g t over two solves it with gain. | Every phase is kept. Only the amplitude grows. | The simulation agrees to a tenth of a percent.',
                  [qu, axl, tl, lv, RT(3, Create(v, rate_func=linear))], [eq, gn], [quick(lu, 5), quick(zc, 5), RT(3.5, Create(u, rate_func=linear))], [zs, ag])
        self.wipe()
        G = dat("billiards_gain.dat")
        lims = col(*[VGroup(T(r"\textbf{%d}" % (i+1), 30, GOLD), T(t, 26, w=5.2)).arrange(RIGHT, buff=.3, aligned_edge=UP) for i, t in enumerate((
            "light that travelled longer is amplified more: the pattern at a fixed frequency changes", "at the loss of the best resonance the cavity becomes a laser and forgets its input",
            "an amplifier that keeps the phase adds at least $(G-1)/2$ quanta of noise"))], buff=.55).move_to([-3.5, -.3, 0])
        g1 = graph(G["g"], G["coll"], w=4.2, h=1.7, color=GOLD, yl="reflections", xr=(0, .25), yr=(0, 25), nx=5, ny=5).move_to([3.9, 1.7, 0])
        g2 = graph(G["g"], G["corr"], w=4.2, h=1.7, color=TEAL, xl="gain per side length", yl="similarity", xr=(0, .25), yr=(.8, 1), nx=5, ny=4).move_to([3.9, -.9, 0])
        gnote = T("simulation in two dimensions; a gain of 0.25 per side length is 83 per cm", 22, MUTED, w=4.8).move_to([3.9, -3.3, 0])
        self.beat('Three limits apply. | First, light that has travelled longer is amplified more, so the pattern at a fixed frequency does change. In the simulation the light lasts for up '
                  'to twenty-four reflections instead of ten, and the pattern keeps a similarity of zero point eight eight. | Second, with enough gain the cavity becomes a laser and forgets '
                  'its input. | Third, an amplifier that keeps the phase adds noise.',
                  [g1[0], g1[2], g2[0], g2[2], gnote], [quick(lims[0], 8), RT(6, Create(g1[1], rate_func=linear), Create(g2[1], rate_func=linear))], lims[1], lims[2])
        self.wipe()
        x0, sc = -1.4, .03; ys = [2.0, 1.0, 0.0, -1.0]
        dd = [("loss of our cavity", 198, MUTED), ("needed for lasing", 158, GOLD), ("membrane of 150 nm", 171, TEAL), ("membrane of 100 nm", 35, CORAL)]
        lab = [T(t, 26).move_to([x0-.3, y, 0], RIGHT) for (t, n, c), y in zip(dd, ys)]; br = [blk(x0, x0+sc*n, y-.25, y+.25, c, .9) for (t, n, c), y in zip(dd, ys)]
        val = [T("%d per cm" % n, 26, c).next_to(b, RIGHT, .2) for (t, n, c), b in zip(dd, br)]
        asm = T("membrane of a III-V semiconductor bonded on the film; 1500 per cm in its wells (assumed)", 22, MUTED).move_to([0, -1.8, 0])
        npm = box(T(r"\textbf{The chip of the paper is not pumped.}", 36), CORAL).move_to([0, -2.9, 0])
        self.beat('Where would the gain come from? Silicon nitride has none. The candidate is a thin membrane of a three-five semiconductor, bonded on the film. | By an estimate with an '
                  'assumed gain, a membrane of one hundred and fifty nanometres could just reach the threshold of lasing. | But a pumped cavity needs its own design. The chip of this paper '
                  'is not pumped.',
                  asm, [*lab, RT(3, LaggedStart(*[GrowFromEdge(b, LEFT) for b in br], lag_ratio=.4)), *val], npm)

        self.closing('A linear cavity has no Lyapunov exponent. Chaos leaves beams that spread, resonances that repel, and speckle. | Copper walls hold the light for about eight reflections: '
                     'just enough, and far from an orbit that never repeats. | The wave solver is two-dimensional and passes its checks. It agrees with bundles of rays. | Gain could keep the '
                     'phases, within limits. But this chip is not pumped.',
                     "A linear cavity has no Lyapunov exponent; chaos leaves beams that spread, resonances that repel, and speckle",
                     "Copper walls hold the light for about 8 reflections: just enough (7.5 needed), and no orbit that never repeats",
                     "The two-dimensional wave solver passes its checks and agrees with bundles of rays",
                     "Gain could keep the phases, within limits; the chip of the paper is not pumped")
