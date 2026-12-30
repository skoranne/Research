"""Part 7: the key.  The arrows of the matrix H, the response curve of the temperature scene, the bars of the
upper-limit scene and of the 21 laser positions are illustrations (marked on screen); every number is from the paper."""
from common import *

CU, DIM, GREY = "#C7783A", "#3A4660", "#5A6680"
NOTE = r"assumed: roughness 1 nm, shape 5 nm; simulation"
_g = np.random.default_rng(7)
def cg(g, *sh): return (g.normal(size=sh)+1j*g.normal(size=sh))/math.sqrt(2)
H0 = cg(_g, 10, 6); DS = cg(_g, 13, 10, 6); DR = cg(_g, 4, 10, 6)       # illustration: design, 13 shape directions, roughness
def chip(k, s=.32, rough=0):
    th = np.random.default_rng(100+k).normal(size=13)/math.sqrt(13)
    return H0+s*np.tensordot(th, DS, 1)+(.07*DR[rough-1] if rough else 0)
def vec(c, z, L, color=BLUE_, sw=3):
    """complex number z as a small arrow centred on c, length L*min(|z|, 1)"""
    a = abs(z); l = L*min(max(a, .1), 1.); u = np.array([z.real, z.imag, 0.])/max(a, 1e-9); n = np.array([-u[1], u[0], 0.]); h = min(.13, .45*l)
    p0, p1 = c-u*l/2, c+u*l/2
    return VGroup(Line(p0, p1-u*h*.7, color=color, stroke_width=sw), Polygon(p1, p1-u*h+n*h*.5, p1-u*h-n*h*.5, color=color, fill_color=color, fill_opacity=1, stroke_width=0))
def cellc(c, cell, p, f): return np.array(c, float)+np.array([(f-2.5)*cell, (4.5-p)*cell, 0.])
def hgrid(Hm, c, cell, color=BLUE_, sw=3):
    """10 x 6 matrix as arrows"""
    return VGroup(*[vec(cellc(c, cell, p, f), Hm[p, f]/1.3, cell*.95, color, sw) for p in range(10) for f in range(6)])
def lattice(c, cell, nr=10, nc=6):
    c = np.array(c, float); w, h = nc*cell, nr*cell
    g = VGroup(Rectangle(width=w+.16, height=h+.16, stroke_color=MUTED, stroke_width=1.5, fill_color=PANEL, fill_opacity=1).move_to(c))
    for i in range(1, nc): g.add(Line([c[0]-w/2+i*cell, c[1]-h/2, 0], [c[0]-w/2+i*cell, c[1]+h/2, 0], color=BG, stroke_width=1.5))
    for i in range(1, nr): g.add(Line([c[0]-w/2, c[1]-h/2+i*cell, 0], [c[0]+w/2, c[1]-h/2+i*cell, 0], color=BG, stroke_width=1.5))
    return g
def shape(c, a, k, e=.08, w=4, dots=True):
    """hexagon with disc whose 12 corner coordinates and radius are displaced (seed k; k = 0: the design), much enlarged"""
    c = np.array(c, float); g = np.random.default_rng(200+k); dv = e*g.normal(size=(6, 2)) if k else np.zeros((6, 2)); dr = float(np.clip(e*g.normal(), -.7*e, .7*e)) if k else 0.
    P = [c+v+np.array([d[0], d[1], 0.]) for v, d in zip(hexv(a), dv)]; R = .76*a+dr
    m = VGroup(Polygon(*P, color=GOLD, stroke_width=w, fill_color="#16233D", fill_opacity=1), Circle(R, color=GOLD, stroke_width=w, fill_color=BG, fill_opacity=1).move_to(c))
    if dots: m.add(Line(c, c+R*np.array([math.cos(2.2), math.sin(2.2), 0.]), color=CORAL, stroke_width=3), VGroup(*[Dot(p, radius=.08, color=CORAL) for p in P]))
    return m
def num(v, places, unit, size=34, color=CORAL, sign=True):
    return DecimalNumber(v, num_decimal_places=places, include_sign=sign, unit=unit, font_size=size, color=color)
def bell(xf, y0, mu, s, h, lo, hi, color=BLUE_, sw=3):
    m = VMobject(color=color, stroke_width=sw); m.set_points_as_corners([[xf(v), y0+h*math.exp(-(v-mu)**2/(2*s*s)), 0] for v in np.linspace(lo, hi, 121)]); return m

class Go(Animation):
    """move a ValueTracker to v; the start value is read when the animation begins (two .animate of one tracker in one beat share one target)"""
    def __init__(self, tr, v, **k): self.v = v; super().__init__(tr, **k)
    def begin(self): self.v0 = self.mobject.get_value(); super().begin()
    def interpolate_mobject(self, alpha): self.mobject.set_value(self.v0+(self.v-self.v0)*self.rate_func(alpha))

class S07(Talk):
    num, title, sub = 7, "The key", "secret bits and repeatability"
    def stop(self, *ms):
        for m in ms: m.clear_updaters()
    def construct(self):
        self.opening("A key must be large, and it must return after every power-up. This part counts the secret bits in the walls of one cavity, "
                     "and shows how an oven, a laser lock and public helper data bring the same numbers back. All of it is simulation; no chip was measured.")
        self.matrix(); self.walls(); self.limit(); self.temperature(); self.oven(); self.lock(); self.helper(); self.misfit(); self.count(); self.four(); self.reading()
        self.closing("The secret is the difference between the matrix of a chip and the design: at most two hundred and six bits in one cavity, for the assumed wall errors. | "
                     "It returns only with an oven around the cavity and the laser held within about three gigahertz. | "
                     "Helper data and a grid bring back the same whole numbers. | "
                     "The simple code keeps about fifty three bits per cavity, so the chip needs four, and their shapes must differ. All of this is simulation.",
                     r"Secret: the matrix $H$ of a chip minus the design; at most 206 bits per cavity (1 nm and 5 nm assumed)",
                     r"It returns only with the cavity in an oven at 130 $^\circ$C and the laser within about 3 GHz",
                     r"Helper data and a grid return the same whole numbers; the misfit shows what does not fit",
                     r"The grid keeps about 53 bits per cavity: four give 212 against 192, if their shapes differ. All simulation")

    # ------------------------------------------------------------------ the matrix H
    def matrix(self):
        self.sec("The matrix H")
        C, ce = np.array([-3.2, -.45, 0.]), .54
        back = lattice(C, ce); HA = chip(1); arr = hgrid(HA, C, ce, sw=3.5).set_z_index(3)
        top = T("6 feeds", 26, GOLD).next_to(back, UP, .18); lef = T("10 readings", 26, GOLD).rotate(PI/2).next_to(back, LEFT, .18)
        zc = np.array([3.3, 1.0, 0.]); d = np.array([math.cos(.7), math.sin(.7), 0.])
        zoom = VGroup(Circle(1.35, color=DIM, stroke_width=2).move_to(zc), Line(zc+LEFT*1.5, zc+RIGHT*1.5, color=DIM, stroke_width=1.5), Line(zc+DOWN*1.5, zc+UP*1.5, color=DIM, stroke_width=1.5),
                      Arrow(zc, zc+1.25*d, buff=0, color=BLUE_, stroke_width=6), Arc(radius=.5, start_angle=0, angle=.7, arc_center=zc, color=CORAL, stroke_width=4),
                      T("amplitude", 24, BLUE_).move_to(zc+np.array([-.45, .85, 0.])), T("phase", 24, CORAL).move_to(zc+np.array([1.0, .2, 0.])))
        fm = M(r"H_{pf}=|H_{pf}|\,e^{i\varphi_{pf}}", size=40).move_to([3.3, -1.05, 0]); cnt = T(r"10 $\times$ 6 = 60 complex numbers", 30).move_to([3.3, -2.0, 0])
        cap = T("arrows: an illustration, not the matrix of the paper", 22, MUTED).move_to([3.3, -2.9, 0])
        self.beat("The secret is a table. Six feeds go in, ten readings come out, and each pair has one complex number: an amplitude and a phase. | "
                  "Draw each as a small arrow. Sixty arrows make the matrix H.",
                  [back, top, lef, zoom], [RT(4, LaggedStart(*[FadeIn(a, scale=.3) for a in arr], lag_ratio=.04)), fm, cnt, cap])
        self.add(arr)
        rr = Rectangle(width=6*ce, height=ce, stroke_color=CORAL, stroke_width=3).move_to(C+UP*1.5*ce); cr = Rectangle(width=ce, height=10*ce, stroke_color=CORAL, stroke_width=3).move_to(C+RIGHT*1.5*ce)
        r2 = col(T("120 real numbers", 32), T("$-$ 15 phases of rows and columns", 30, CORAL), T("$-$ 1 total power", 30, CORAL), T("= 104 numbers remain", 34, TEAL), buff=.4).move_to([3.4, .2, 0])
        self.beat("Not all of it counts. The guides outside the cavity turn each row | and each column by a phase that drifts. | "
                  "So fifteen phases and the total power are removed: of one hundred and twenty real numbers, one hundred and four remain.",
                  [FadeIn(rr)]+[Rotate(arr[3*6+f], 1.1, about_point=cellc(C, ce, 3, f)) for f in range(6)],
                  [FadeOut(rr), FadeIn(cr)]+[Rotate(arr[p*6+4], -.9, about_point=cellc(C, ce, p, 4)) for p in range(10)],
                  [FadeOut(cr), FadeOut(VGroup(zoom, fm, cnt, cap)), Transform(arr, hgrid(HA, C, ce, sw=3.5)), FadeIn(r2)])
        des = hgrid(H0, C, ce, MUTED, 3.5).set_z_index(2)
        c1 = card("The attacker (assumed)", "knows the design, its matrix (grey) and the statistics of the errors", w=4.6, color=CORAL).move_to([3.5, 1.1, 0])
        c2 = card("Secret", "only the difference between this chip and the design", w=4.6, color=TEAL).move_to([3.5, -1.6, 0])
        self.beat("We assume the attacker knows the design and its matrix, shown in grey. | Only the difference to the design can be secret.",
                  [FadeOut(r2), FadeIn(des), FadeIn(c1)], [RT(3, Transform(arr, hgrid(H0, C, ce, sw=3.5), rate_func=there_and_back)), c2])

    # ------------------------------------------------------------------ shape and roughness
    def walls(self):
        self.sec("Walls that move by nanometres")
        C, ce, CV, a = np.array([4.2, -.45, 0.]), .48, np.array([-3.3, -.7, 0.]), 2.15
        back = lattice(C, ce); ttl = T("matrix $H$", 24, MUTED).next_to(back, UP, .15); arr = hgrid(H0, C, ce).set_z_index(3)
        cv = shape(CV, a, 0)
        ghost = VGroup(DashedVMobject(Polygon(*[CV+v for v in hexv(a)], color=INK, stroke_width=1.5), num_dashes=72), DashedVMobject(Circle(.76*a, color=INK, stroke_width=1.5).move_to(CV), num_dashes=48)).set_z_index(2)
        l13 = T("12 coordinates + 1 radius = 13 numbers", 28).move_to([-3.3, 2.75, 0]); note = T("errors of 5 nm (assumed), drawn much enlarged", 22, MUTED).move_to([-3.3, -3.25, 0])
        self.beat("First the shape. Six corners have twelve coordinates, and the disc has a radius: thirteen numbers. | "
                  "Move them by five nanometres, an assumed error, drawn much enlarged, and the arrows turn. | Another chip: other arrows.",
                  [back, ttl, arr, cv, l13], [Transform(cv, shape(CV, a, 1)), Transform(arr, hgrid(chip(1), C, ce)), FadeIn(ghost), FadeIn(note)],
                  [Transform(cv, shape(CV, a, 2)), Transform(arr, hgrid(chip(2), C, ce))])
        s1 = T(r"two chips share 52 \% of symbols; chance: 6 \%", 26).move_to([-3.3, 2.75, 0]); s2 = pill("13 numbers: at most 77 bits", TEAL, 26).move_to([-3.3, 2.0, 0])
        self.beat("In simulation, two such chips still share fifty two percent of their symbols, where chance gives six. | "
                  "With only thirteen numbers behind it, the shape holds at most seventy seven bits.",
                  [Transform(cv, shape(CV, a, 3)), Transform(arr, hgrid(chip(3), C, ce)), FadeOut(l13), FadeIn(s1)], s2)
        # roughness: one wall, magnified
        xs = np.linspace(-6.3, -.5, 240); yw = .95
        def wall(k):
            g = np.random.default_rng(300+k); rho = math.exp(-(xs[1]-xs[0])/.5); dd = [g.normal()]
            for _ in xs[1:]: dd.append(rho*dd[-1]+math.sqrt(1-rho*rho)*g.normal())
            P = [np.array([x, yw+.15*y, 0.]) for x, y in zip(xs, dd)]; l = VMobject(color=GOLD, stroke_width=3); l.set_points_as_corners(P)
            return VGroup(Polygon(*P, [xs[-1], 2.15, 0], [xs[0], 2.15, 0], stroke_width=0, fill_color=CU, fill_opacity=.6), l)
        film = Rectangle(width=5.8, height=2.15, stroke_width=0, fill_color="#16233D", fill_opacity=1).move_to([-3.4, 2.15, 0], UP)
        wl = wall(1); dl = DashedLine([xs[0], yw, 0], [xs[-1], yw, 0], color=INK, stroke_width=1.5, dash_length=.08)
        lc = T("copper", 24, INK).move_to([-5.7, 1.85, 0]); lf = T("film", 24, BLUE_).move_to([-5.85, .25, 0]); lt = T("one wall, strongly magnified", 24, MUTED).move_to([-3.4, 2.6, 0])
        rt = T("1 nm rms, correlated over 50 nm (both assumed)", 24).move_to([-3.4, -.4, 0])
        self.beat("Roughness is richer. An etched wall is uneven along its whole length, so it has many more degrees of freedom. | "
                  "We assume one nanometre, correlated over fifty nanometres.",
                  [FadeOut(VGroup(cv, ghost, s1, s2, note)), FadeIn(VGroup(film, wl, dl, lc, lf, lt))], [RT(3, Transform(wl, wall(2))), Transform(arr, hgrid(chip(3, rough=1), C, ce)), FadeIn(rt)])
        gx = np.linspace(-5.2, -1.3, 160)
        gp = VMobject(color=BLUE_, stroke_width=2.5); gp.set_points_as_corners([[x, .62+.16*math.sin(9.1*x)*math.cos(1.3*x+.4), 0] for x in gx])
        gf = VMobject(color=TEAL, stroke_width=2.5); gf.set_points_as_corners([[x, .24+.16*math.sin(7.3*x+1.)*math.cos(.9*x), 0] for x in gx])
        lgp = M("g_p", size=26, color=BLUE_).move_to([-.9, .66, 0]); lgf = M("g_f", size=26, color=TEAL).move_to([-.9, .22, 0])
        fm = M(r"\delta H_{pf}=\frac{i\omega}{2}\int d(s)\,g_p(s)\,g_f(s)\,ds", size=38).move_to([-3.4, -1.55, 0]); p16 = pill("16 simulations, one per port, cover every wall", TEAL, 24).move_to([-3.4, -2.85, 0])
        self.beat("Its effect follows from reciprocity: | sixteen simulations, one per port, give the response to every small displacement.",
                  [gp, gf, lgp, lgf, fm], [RT(3, Transform(wl, wall(3))), Transform(arr, hgrid(chip(3, rough=2), C, ce)), FadeIn(p16)])

    # ------------------------------------------------------------------ upper limit
    def limit(self):
        self.sec("The upper limit")
        x0, yb, n = -6.1, -2.1, 24
        bits = [.5*math.log2(1+2**(11-.62*k)) for k in range(n)]                # sketch
        bars = VGroup(*[Rectangle(width=.15, height=.55*b, stroke_width=0, fill_color=BLUE_, fill_opacity=1).move_to([x0+.2*(k+.5), yb, 0], DOWN) for k, b in enumerate(bits)])
        nb = Rectangle(width=4.9, height=.4, stroke_width=0, fill_color=CORAL, fill_opacity=.45).move_to([x0+2.4, yb, 0], UP)
        ln = T("noise $v$: error of a rereading", 22, CORAL).move_to([-3.7, -2.85, 0]); ls = T(r"signal $\lambda_k$: change of $H$ between chips", 22, BLUE_).move_to([-3.0, 1.4, 0])
        ld = T("directions in which chips vary (sketch)", 22, MUTED).move_to([-3.7, -3.3, 0])
        fm = M(r"\text{bits}\;\le\;\sum_k \tfrac12\log_2\!\Big(1+\frac{\lambda_k}{v}\Big)", size=38).move_to([-3.6, 2.5, 0])
        self.beat("How many bits is that? Take the change of H as signal, and the error of a rereading as noise. | "
                  "Each direction in which chips vary gives half the logarithm of one plus signal over noise.",
                  [nb, ln, ls, ld, RT(3, LaggedStart(*[GrowFromEdge(b, DOWN) for b in bars], lag_ratio=.05))], fm)
        tab = grid([["rms (nm)", "roughness only", "+ 5 nm shape"], ["0.5", "62", "128"], ["1", "127", "184"], ["2", "214", "260"], ["3", "271", "310"]], size=24).move_to([3.6, 1.2, 0])
        tt_ = T("upper limit (bits), laser within 3 GHz", 24, MUTED).next_to(tab, UP, .25); hl = SurroundingRectangle(tab[9], color=GOLD, buff=.1, stroke_width=3)
        p206 = pill("with oven and lock: 206 bits", TEAL, 26).move_to([3.6, -.55, 0]); foot = T(NOTE, 22, MUTED).move_to([3.6, -3.4, 0])
        self.beat("For one cavity, with one nanometre of roughness and five in shape, both assumed, and the laser within three gigahertz, the sum is one hundred and eighty four bits. | "
                  "With the oven and the lock that follow, two hundred and six.", [tt_, tab, hl, foot], p206)
        c1 = card("An upper limit", "for an ideal code, on average: what two readings of one chip share", w=5.0).move_to([3.6, 1.45, 0])
        c2 = card("A hash needs min-entropy", "it counts the most likely case, and it is smaller", w=5.0, color=CORAL).move_to([3.6, -2.0, 0])
        self.beat("Mind what kind of number this is: an upper limit for an ideal code, on average. | A hash needs min-entropy, which is smaller.",
                  [FadeOut(VGroup(tt_, tab, hl)), FadeIn(c1)], c2)

    # ------------------------------------------------------------------ temperature
    def temperature(self):
        self.sec("Temperature")
        g = np.random.default_rng(5); fn = np.arange(-3000, 3000, 26.)+g.uniform(-8, 8, 231); Aa = cg(g, 10, 231); Bb = cg(g, 6, 231)
        def Hres(f): return (Aa/((f-fn)/220.+1j)) @ Bb.T                      # sketch: overlapping resonances 440 GHz wide
        nrm = math.sqrt(np.mean(abs(Hres(0.))**2)); ff = np.linspace(-1250, 1250, 501); RR = np.array([abs(Hres(f))**2 for f in ff]).reshape(len(ff), 60); kb = int(np.argmax(RR.std(0)/RR.max(0))); R = RR[:, kb]/RR[:, kb].max()        # the pair of feed and reading with the most contrast
        fx = lambda f: -2.75+f*.00456; y0, hg = -1.0, 2.7
        Tc = ValueTracker(25.)
        def sh(): t = Tc.get_value(); return 284*(25-t)/65 if t < 25 else -436*(t-25)/100
        i0 = int(np.argmin(abs(fn)))
        cur = always_redraw(lambda: VMobject(color=BLUE_, stroke_width=3).set_points_as_corners([[fx(f), y0+.1+hg*np.interp(f-sh(), ff, R), 0] for f in np.linspace(-800, 800, 161)]))
        comb = always_redraw(lambda: VGroup(*[Line([fx(f+sh()), y0-.08, 0], [fx(f+sh()), y0-.36, 0], color=CORAL if i == i0 else MUTED, stroke_width=4 if i == i0 else 1.5) for i, f in enumerate(fn) if -800 < f+sh() < 800]))
        dot = always_redraw(lambda: Dot([fx(0), y0+.1+hg*np.interp(-sh(), ff, R), 0], radius=.09, color=LIME))
        las = Line([fx(0), y0-.45, 0], [fx(0), 2.0, 0], color=LIME, stroke_width=3); ll = T("laser", 24, LIME).next_to(las, UP, .08)
        ax = Line([fx(-800), y0, 0], [fx(800), y0, 0], color=MUTED, stroke_width=2)
        tl = VGroup(*[T("$%d$" % v, 20, MUTED).move_to([fx(v), y0-.62, 0]) for v in (-800, -400, 0, 400, 800)]); axt = T("frequency from the laser (GHz)", 22, MUTED).move_to([-2.75, y0-1.0, 0])
        sk = T("response (sketch)", 20, MUTED).move_to([-5.5, 1.95, 0])
        sx = lambda t: -5.4+(t+40)/165*5.3; ys = -2.75
        sl = VGroup(Line([sx(-40), ys, 0], [sx(125), ys, 0], color=MUTED, stroke_width=3), *[Line([sx(t), ys-.1, 0], [sx(t), ys+.1, 0], color=MUTED, stroke_width=2) for t in (-40, 25, 125)])
        slt = VGroup(T("$-40$", 20, MUTED).move_to([sx(-40), ys-.4, 0]), T("25", 20, MUTED).move_to([sx(25), ys-.4, 0]), T(r"125 $^\circ$C", 20, MUTED).move_to([sx(125)+.15, ys-.4, 0]))
        sd = always_redraw(lambda: Dot([sx(Tc.get_value()), ys, 0], radius=.12, color=CORAL))
        d1 = num(25, 0, r"^{\circ}\mathrm{C}"); d2 = num(0, 0, r"\,\mathrm{GHz}", color=BLUE_)
        r1 = VGroup(T("chip at", 28), d1).arrange(RIGHT, buff=.2).move_to([-5.0, 2.8, 0]); r2 = VGroup(T("resonances moved by", 28), d2).arrange(RIGHT, buff=.2).move_to([-.5, 2.8, 0])
        d1.add_updater(lambda m: m.set_value(Tc.get_value())); d2.add_updater(lambda m: m.set_value(sh()))
        C, ce = np.array([4.9, -.5, 0.]), .44; back = lattice(C, ce); ttl = T("$H$ at the laser frequency", 22, MUTED).next_to(back, UP, .15)
        arr = always_redraw(lambda: hgrid(Hres(-sh())/nrm, C, ce))
        stat = VGroup(las, ll, ax, tl, axt, sk, sl, slt, r1, r2)
        self.add(back, cur, comb, dot, sd, arr)
        self.beat("Now the enemy: temperature. This sketch shows the response of the cavity against frequency. The laser is the fixed green line. | "
                  "Cool the chip from twenty five degrees to minus forty, and the resonances move up by two hundred and eighty four gigahertz. | "
                  "Heat it to one hundred and twenty five, and they move down by four hundred and thirty six.",
                  [stat, ttl], RT(6, Go(Tc, -40)), RT(7, Go(Tc, 125)))
        ps = pill("4.4 GHz per kelvin", GOLD, 24).move_to([1.7, -2.75, 0])
        self.beat("The laser now meets another part of the response, and every arrow changes.", [ps, RT(5, Go(Tc, 25))])
        self.stop(cur, comb, dot, sd, arr, d1, d2)
        xb = [-5.6+1.3*i for i in range(5)]; yb = -1.9; tp = ["$-40$", "0", "25", "85", "125"]; eq = [34, 63, 100, 44, 17]
        bars = VGroup(*[Rectangle(width=.7, height=.034*e, stroke_width=0, fill_color=TEAL if e == 100 else CORAL, fill_opacity=1).move_to([x, yb, 0], DOWN) for x, e in zip(xb, eq)])
        bn = VGroup(*[T(r"%d \%%" % e, 24).next_to(b, UP, .1) for b, e in zip(bars, eq)]); bt = VGroup(*[T(t+r" $^\circ$C", 22, MUTED).move_to([x, yb-.3, 0]) for x, t in zip(xb, tp)])
        ch = DashedLine([-6.2, yb+.034*6, 0], [.4, yb+.034*6, 0], color=MUTED, stroke_width=2); cl = T(r"chance: 6 \%", 20, MUTED).next_to(ch, RIGHT, .1)
        bh = T("equal symbols with the wavelength fixed, in simulation", 24).move_to([-2.6, 2.75, 0])
        self.beat("Without a lock, the device key fails at every temperature corner except twenty five degrees.",
                  [FadeOut(VGroup(stat, cur, comb, dot, sd, ps), run_time=.6), FadeIn(VGroup(bars, bn, bt, ch, cl, bh))])
        self.stop(arr); self.wipe()
        # the copper wall
        Tw = ValueTracker(25.); gro = lambda: .0085*(Tw.get_value()-25); XC, W0 = -3.5, 1.5
        fil = Rectangle(width=2.9, height=3.2, stroke_width=0, fill_color="#1F4F9A", fill_opacity=.45).move_to([XC, -.2, 0], RIGHT)
        oxi = Rectangle(width=2.9, height=3.2, stroke_width=0, fill_color=PANEL, fill_opacity=1).move_to([XC, -.2, 0], LEFT)
        wr = always_redraw(lambda: Rectangle(width=W0*(1+gro()/3.), height=3.2, stroke_color=GOLD, stroke_width=2, fill_color=CU, fill_opacity=1).move_to([XC, -.2, 0]))
        fc = VGroup(*[DashedLine([XC+s*W0/2, -2.0, 0], [XC+s*W0/2, 1.6, 0], color=INK, stroke_width=1.5, dash_length=.08) for s in (-1, 1)]).set_z_index(2)
        lw = T(r"copper wall, 0.3 $\mu$m", 26, CU).move_to([XC, 1.95, 0]); lfi = T("film", 24, BLUE_).move_to([-5.65, -.2, 0]); lox = T("oxide", 24, MUTED).move_to([-1.4, -.2, 0])
        e1 = num(25, 0, r"^{\circ}\mathrm{C}"); e2 = num(0, 2, r"\,\mathrm{nm}")
        q1 = VGroup(T("chip at", 26), e1).arrange(RIGHT, buff=.2).move_to([XC, 2.7, 0]); q2 = VGroup(T("width", 26), e2).arrange(RIGHT, buff=.2).move_to([XC, -2.3, 0])
        e1.add_updater(lambda m: m.set_value(Tw.get_value())); e2.add_updater(lambda m: m.set_value(gro()))
        en = T("change drawn 100 times enlarged", 22, MUTED).move_to([XC, -3.0, 0])
        cr = card("In the test (simulation)", "walls grown by 0.85 nm: 0 of 8 keys survive", w=4.6, color=CORAL).move_to([3.5, .7, 0])
        cs = T(r"an upper limit: expansion of bulk copper assumed; at $-40\,^\circ$C the wall shrinks by 0.55 nm", 22, MUTED, w=4.8).move_to([3.5, -1.3, 0])
        self.add(fil, oxi, wr, fc)
        self.beat("Even a laser that follows exactly is not enough, because the copper expands. | "
                  "A wall of zero point three micrometres grows by up to zero point eight five nanometres at one hundred and twenty five degrees, with bulk expansion assumed. | "
                  "In the test, none of eight keys survived that.",
                  [lw, lfi, lox, q1, q2, en], RT(6, Go(Tw, 125)), [cr, cs])
        self.stop(wr, e1, e2)

    # ------------------------------------------------------------------ oven
    def oven(self):
        self.sec("Remedy one: an oven")
        CO = np.array([-3.7, -.4, 0.]); tb = Table(a=1.5, r=.76, c=CO); Tf = ValueTracker(25.); uo = ValueTracker(0.)
        def Tout(): u = uo.get_value(); return 25-65*u if u <= 1 else -40+165*(u-1)
        sheet = always_redraw(lambda: Square(4.0, stroke_color=CORAL, stroke_width=3, fill_color=CORAL, fill_opacity=.06+.32*(Tf.get_value()-25)/105).move_to(CO))
        lh = T(r"heater sheet, 80 $\mu$m", 26, CORAL).move_to(CO+UP*2.3); lcv = T(r"cavity, 60 $\mu$m across", 22, MUTED).move_to(CO+DOWN*2.3)
        y0, y1, lo, hi = -2.1, 1.5, -50., 140.; yy = lambda t: y0+(y1-y0)*(t-lo)/(hi-lo)
        def thermo(x, val, color):
            tube = RoundedRectangle(corner_radius=.2, width=.4, height=y1-y0+.2, stroke_color=MUTED, stroke_width=2, fill_color=PANEL, fill_opacity=1).move_to([x, (y0+y1)/2, 0])
            return tube, always_redraw(lambda: Rectangle(width=.2, height=max(yy(val())-y0, .02), stroke_width=0, fill_color=color, fill_opacity=1).move_to([x, y0, 0], DOWN))
        t1, f1 = thermo(1.6, Tout, BLUE_); t2, f2 = thermo(3.6, Tf.get_value, CORAL)
        l1 = T("outside", 26).move_to([1.6, -2.7, 0]); l2 = T("film", 26).move_to([3.6, -2.7, 0])
        n1 = num(25, 0, r"^{\circ}\mathrm{C}", color=BLUE_).move_to([1.6, 2.1, 0]); n2 = num(25, 0, r"^{\circ}\mathrm{C}").move_to([3.6, 2.1, 0])
        n1.add_updater(lambda m: m.set_value(Tout())); n2.add_updater(lambda m: m.set_value(Tf.get_value()))
        tk = VGroup(*[VGroup(Line([1.25, yy(t), 0], [1.38, yy(t), 0], color=MUTED, stroke_width=2), T(s, 20, MUTED).move_to([.85, yy(t), 0])) for t, s in ((-40, "$-40$"), (25, "25"), (125, "125"))])
        l130 = DashedLine([1.95, yy(130), 0], [4.3, yy(130), 0], color=CORAL, stroke_width=2); t130 = T(r"130 $^\circ$C", 22, CORAL).next_to(l130, RIGHT, .1)
        pw = num(0, 2, r"\,\mathrm{W}", size=36, color=GOLD, sign=False); pg = VGroup(T("heater power", 24, MUTED), pw).arrange(DOWN, buff=.15).move_to([5.6, -.9, 0])
        pw.add_updater(lambda m: m.set_value(.00352*(Tf.get_value()-Tout())))
        th = VGroup(t1, t2, l1, l2, n1, n2, tk, l130, t130, pg)
        self.beat("So the cavity gets an oven. | A heater sheet of eighty micrometres above it holds the film at one hundred and thirty degrees, just above the highest temperature outside. | "
                  "Whatever the weather, the cavity stays the same.",
                  [tb, FadeIn(sheet), lh, lcv, th, FadeIn(f1), FadeIn(f2)], RT(4, Go(Tf, 130)), RT(7, Go(uo, 2, rate_func=linear)))
        self.stop(f1, f2, n1, n2, pw, sheet)
        X0, sc, yt = .9, 3.0, -.5
        seg = VGroup(Rectangle(width=.3*sc, height=.5, stroke_width=0, fill_color=CORAL, fill_opacity=1).move_to([X0, yt, 0], LEFT),
                     Rectangle(width=1.2*sc, height=.5, stroke_width=0, fill_color=DIM, fill_opacity=1).move_to([X0+.3*sc, yt, 0], LEFT),
                     Rectangle(width=1.0, height=.5, stroke_width=0, fill_color=TEAL, fill_opacity=1).move_to([X0+1.5*sc, yt, 0], LEFT))
        sgl = VGroup(T("film settles", 22, CORAL).move_to([X0+.15*sc, yt+.55, 0]), T("the silicon around it follows", 20).move_to(seg[1]), T("read", 22, TEAL).move_to([X0+1.5*sc+.5, yt+.55, 0]),
                     T("0", 20, MUTED).move_to([X0, yt-.5, 0]), T("0.3 ms", 20, MUTED).move_to([X0+.3*sc, yt-.5, 0]), T("1.5 ms", 20, MUTED).move_to([X0+1.5*sc, yt-.5, 0]))
        cost = pill(r"3.5 mW/K: 0.6 W at $-40\,^\circ$C", GOLD, 26).move_to([3.6, 1.9, 0]); tt_ = T("after the oven is switched on", 22, MUTED).move_to([3.6, .75, 0])
        cl = card("Limit", r"an oven can heat but not cool: at 125 $^\circ$C outside only 5 K are left", w=4.8, color=CORAL, bs=26).move_to([3.6, -2.45, 0])
        self.beat("That costs zero point six watts at minus forty degrees. The film settles within zero point three milliseconds; the chip waits one point five. | And an oven can heat, but not cool.",
                  [FadeOut(th, run_time=.6), FadeOut(VGroup(f1, f2), run_time=.6), FadeIn(VGroup(cost, tt_, seg, sgl))], cl)

    # ------------------------------------------------------------------ laser lock
    def lock(self):
        self.sec("Remedy two: the laser lock")
        RC, Rr = np.array([-4.2, -.1, 0.]), 1.0; yb_, yt_ = RC[1]-Rr-.12, RC[1]+Rr+.12
        ring = VGroup(Circle(Rr, color=BLUE_, stroke_width=5).move_to(RC), Line([-5.9, yb_, 0], [-2.3, yb_, 0], color=BLUE_, stroke_width=5), Line([-6.0, yt_, 0], [-2.3, yt_, 0], color=BLUE_, stroke_width=5),
                      Arrow([-6.85, yb_, 0], [-5.9, yb_, 0], buff=0, color=LIME, stroke_width=5), Square(.3, stroke_width=0, fill_color=VIO, fill_opacity=1).move_to([-2.15, yb_, 0]),
                      Square(.3, stroke_width=0, fill_color=TEAL, fill_opacity=1).move_to([-6.15, yt_, 0]), Arc(radius=Rr+.2, start_angle=-.7, angle=1.4, arc_center=RC, color=CORAL, stroke_width=7))
        rl = VGroup(T("laser", 24, LIME).move_to([-6.35, yb_-.4, 0]), T("through", 22, VIO).move_to([-2.45, yb_-.4, 0]), T("drop", 22, TEAL).move_to([-6.15, yt_+.4, 0]), T("heater", 22, CORAL).move_to([-2.3, RC[1], 0]),
                    col(T("ring", 24, MUTED), T(r"20 $\mu$m radius", 20, MUTED), buff=.1, edge=ORIGIN).move_to(RC))
        fs = np.linspace(-40, 40, 161); L = lambda f: 1/(1+(2*f/16.8)**2); Dv = lambda f: .88*L(f); Tv = lambda f: 1-.996*L(f)
        g = graph(fs, [Dv(f) for f in fs], w=5.4, h=2.8, color=TEAL, xl="laser frequency from the line centre (GHz)", yl="share of the light", xr=(-40, 40), yr=(0, 1), nx=4, ny=2).move_to([3.5, -.75, 0])
        g.add(curve(g, fs, [Tv(f) for f in fs], VIO))
        ld = T("drop: a line 17 GHz wide", 22, TEAL).next_to(g.ax.c2p(0, 1.), UP, .15); lt = T("through", 22, VIO).move_to(g.ax.c2p(-29, .62))
        self.beat("The laser is held by a ring filter of twenty micrometres radius. | "
                  "Light on resonance leaves at the drop port, the rest passes through. The line is seventeen gigahertz wide.", [ring, rl], [g, ld, lt])
        ul = ValueTracker(0.)
        def fl(): u = ul.get_value(); return 7.9+(12 if u < 1 else -9)*math.sin(PI*(u % 1))
        lz = always_redraw(lambda: Line(g.ax.c2p(fl(), 0), g.ax.c2p(fl(), 1), color=LIME, stroke_width=3))
        ld1 = always_redraw(lambda: Dot(g.ax.c2p(fl(), Dv(fl())), radius=.08, color=TEAL)); ld2 = always_redraw(lambda: Dot(g.ax.c2p(fl(), Tv(fl())), radius=.08, color=VIO))
        lk = Circle(.16, color=GOLD, stroke_width=4).move_to(g.ax.c2p(7.9, Dv(7.9)))
        lkt = T("lock point: 7.9 GHz beside the centre, where both outputs are equal", 24, GOLD, w=5.6).move_to([3.5, 2.65, 0])
        sv = num(0, 2, None, size=36, color=GOLD); sg = VGroup(M(r"\text{signal}=\frac{D-T}{D+T}=", size=34), sv).arrange(RIGHT, buff=.2).move_to([-4.2, -2.45, 0])
        sv.add_updater(lambda m: m.set_value((Dv(fl())-Tv(fl()))/(Dv(fl())+Tv(fl())))); sn = T("the laser power cancels", 22, MUTED).move_to([-4.2, -3.3, 0])
        cn = T(r"capture from $-7$ to $+300$ GHz beside the line; ring lines every 1108 GHz", 20, MUTED, w=5.8).move_to([3.5, -3.35, 0])
        self.add(lz, ld1, ld2)
        self.beat("The lock point lies on the flank, seven point nine gigahertz beside the centre, where both outputs are equal. | "
                  "The signal is their difference over their sum, so the laser power cancels. | When the laser drifts, a digital integrator pulls it back.",
                  [lk, lkt], [sg, sn], [RT(6, Go(ul, 2, rate_func=linear)), cn])
        self.stop(lz, ld1, ld2, sv)

    # ------------------------------------------------------------------ helper data and grid
    def helper(self):
        self.sec("Helper data and the grid")
        C, ce = np.array([-5.0, -.3, 0.]), .4; back = lattice(C, ce); ac = hgrid(chip(1), C, ce, sw=2.5).set_z_index(3); ad = hgrid(H0, C, ce, MUTED, 2.5).set_z_index(2)
        lb = T("chip and design", 22, MUTED).next_to(back, DOWN, .15)
        g = np.random.default_rng(42); vv = np.clip(g.normal(size=42)*np.linspace(1.5, .35, 42), -2.2, 2.2)
        lol = VGroup(*[VGroup(Line([-2.3+.2*k, -.3, 0], [-2.3+.2*k, -.3+v, 0], color=BLUE_, stroke_width=3), Dot([-2.3+.2*k, -.3+v, 0], radius=.06, color=BLUE_)) for k, v in enumerate(vv)])
        axl = Line([-2.5, -.3, 0], [6.1, -.3, 0], color=MUTED, stroke_width=1.5); arw = arrow([-3.65, -.3, 0], [-2.65, -.3, 0])
        lab = T("42 values: chip minus design, along the directions in which chips vary most", 24, w=7.0).move_to([1.9, 2.7, 0])
        self.beat("Still, no two readings are exactly equal. | "
                  "So the chip projects the difference to the design on the forty two directions in which chips vary most.",
                  [back, ad, ac, lb], [arw, axl, RT(3, LaggedStart(*[FadeIn(l, shift=UP*.1) for l in lol], lag_ratio=.05)), lab])
        self.wipe()
        yl = -.5; X = lambda v: -5.4+1.8*v
        nl = Line([-6.4, yl, 0], [6.4, yl, 0], color=MUTED, stroke_width=2.5)
        gp = VGroup(*[Line([X(k), yl-.22, 0], [X(k), yl+.22, 0], color=GOLD, stroke_width=4) for k in range(7)]); gl = VGroup(*[T(str(k), 28, MUTED).move_to([X(k), yl-.55, 0]) for k in range(7)])
        hb = VGroup(*[DashedLine([X(k+.5), yl-.3, 0], [X(k+.5), yl+.45, 0], color=GREY, stroke_width=1.5, dash_length=.06) for k in range(6)])
        v0 = Dot([X(3.30), yl, 0], radius=.11, color=BLUE_).set_z_index(3); vl = T("a value at enrolment", 26, BLUE_).move_to([X(3.30), yl+1.15, 0])
        ring3 = Circle(.32, color=GOLD, stroke_width=4).move_to([X(3), yl, 0]); s3 = T("whole number 3: the secret", 26, GOLD).move_to([X(3), yl-1.25, 0])
        ca = CurvedArrow([X(3.30), yl+.22, 0], [X(3)+.06, yl+.38, 0], angle=1.3, color=GOLD, stroke_width=3, tip_length=.14)
        off = Line([X(3), yl, 0], [X(3.30), yl, 0], color=CORAL, stroke_width=10).set_z_index(2); ol = T("offset $+0.30$: public helper data", 26, CORAL).move_to([3.3, yl+.6, 0])
        self.beat("Put one of these values on a number line with a grid. | At enrolment it is rounded to the nearest grid point. That whole number, here three, is secret. | "
                  "The distance to it, the offset, is public helper data.", [nl, gp, gl, hb, v0, vl], [ring3, ca, s3], [off, ol])
        v1 = Dot([X(3.42), yl, 0], radius=.11, color=VIO).set_z_index(4); v1l = T("read again: a small error", 26, VIO).move_to([X(3.42)+.6, yl+1.15, 0])
        ma = Arrow([X(3.42), yl+.5, 0], [X(3.12), yl+.5, 0], buff=0, color=CORAL, stroke_width=4, max_tip_length_to_length_ratio=.3)
        same = T("the same whole number: the same key", 30, TEAL).move_to([0, 2.2, 0])
        self.beat("After the next power-up the value is read again, with a small error. | Subtract the public offset, and it lands close to the same grid point. | "
                  "Rounding removes the error: the same whole number, the same key.",
                  [FadeOut(vl), FadeOut(ca), v0.animate.set_opacity(.35), FadeIn(v1), FadeIn(v1l)], [Transform(v1, Dot([X(3.12), yl, 0], radius=.11, color=VIO)), FadeIn(ma)],
                  [Transform(v1, Dot([X(3), yl, 0], radius=.11, color=VIO)), FadeOut(v1l), FadeOut(ma), FadeIn(same), Indicate(ring3, color=TEAL)])
        mu, s = 2.6, 1.15; bl = bell(X, yl+.12, mu, s, 2.3, -.5, 6.5); bh = lambda v: yl+.12+2.3*math.exp(-(v-mu)**2/(2*s*s))
        cd = VGroup(*[VGroup(Line([X(k+.3), yl, 0], [X(k+.3), bh(k+.3), 0], color=CORAL, stroke_width=2.5), Dot([X(k+.3), bh(k+.3), 0], radius=.09, color=CORAL)) for k in range(7)])
        cdl = T("the public offset $+0.30$ leaves these candidates", 26, CORAL).move_to([0, 2.8, 0])
        qa = DoubleArrow([X(5), yl+.5, 0], [X(6), yl+.5, 0], buff=0, color=GOLD, stroke_width=3, tip_length=.15); ql = M("q", size=30, color=GOLD).next_to(qa, UP, .08)
        sa = DoubleArrow([X(mu-s), yl+1.0, 0], [X(mu), yl+1.0, 0], buff=0, color=BLUE_, stroke_width=3, tip_length=.15); sl = M("s", size=30, color=BLUE_).move_to([X(1.8), yl+1.28, 0])
        fm = M(r"-\log_2\operatorname{erf}\!\Big(\frac{q}{2\sqrt2\,s}\Big)\ \ \text{bits stay secret per value}", size=34).move_to([0, -2.35, 0])
        rule = pill("step $q$: one cavity fails once in $10^6$ readings, if the error is Gaussian", GOLD, 22).move_to([0, -3.3, 0])
        self.beat("The offset tells where the value sits in its cell, but not in which cell. | The step is chosen so that one cavity fails once in a million readings.",
                  [FadeOut(VGroup(v0, v1, same, off, ol, s3, ring3)), FadeIn(VGroup(bl, cd, cdl))], [qa, ql, sa, sl, fm, rule])

    # ------------------------------------------------------------------ misfit and fine step
    def misfit(self):
        self.sec("The misfit and the fine step")
        g = np.random.default_rng(8); zz = g.normal(size=42)*.07; uu = (g.permutation(42)+.5)/42-.5; yy = g.uniform(.4, 1.75, 42)
        tm = ValueTracker(0.); dp = lambda: (1-tm.get_value())*zz+tm.get_value()*uu
        dots = always_redraw(lambda: VGroup(*[Dot([9*d, y, 0], radius=.07, color=BLUE_) for d, y in zip(dp(), yy)]))
        cell = VGroup(Line([-4.5, .15, 0], [4.5, .15, 0], color=MUTED, stroke_width=2), Line([0, .15, 0], [0, 2.0, 0], color=GOLD, stroke_width=4),
                      DashedLine([-4.5, .15, 0], [-4.5, 2.0, 0], color=GREY, stroke_width=2), DashedLine([4.5, .15, 0], [4.5, 2.0, 0], color=GREY, stroke_width=2))
        cl = VGroup(T("grid point", 22, GOLD).move_to([0, 2.25, 0]), M(r"-\tfrac12\,q", size=28, color=MUTED).move_to([-4.5, -.2, 0]), M(r"+\tfrac12\,q", size=28, color=MUTED).move_to([4.5, -.2, 0]),
                    T("the 42 corrected values, each relative to its grid point", 24, MUTED).move_to([0, 2.85, 0]))
        mv = num(0, 3, None, size=40, color=GOLD, sign=False); mr = VGroup(T("misfit", 34), M("=", size=36), mv).arrange(RIGHT, buff=.2).move_to([0, -1.0, 0])
        mv.add_updater(lambda m: m.set_value(float(np.mean(dp()**2)))); md = T("mean square distance to the grid, in units of the step squared", 24, MUTED).move_to([0, -1.75, 0])
        pn = pill("no relation to the grid: 1/12 = 0.083", CORAL, 26).move_to([0, -2.75, 0])
        self.add(dots)
        self.beat("The offsets have a second use. | If laser and cavity disagree, the corrected values no longer lie near grid points. | "
                  "Their mean square distance to the grid, in units of the step squared, is the misfit. | With no relation to the grid it is zero point zero eight three.",
                  [cell, cl], RT(4, Go(tm, .5)), [mr, md], [RT(3.5, Go(tm, 1.)), pn])
        self.stop(dots, mv); self.wipe()
        xi = lambda i: -5+.5*i; yb, S = -2.1, 36.; gm = np.random.default_rng(9); mi = [min(.083+gm.uniform(-.005, .005), .004+.0016*(i-13)**2) for i in range(21)]     # sketch
        pos = ValueTracker(0.); seen = [0.]
        def mk():
            seen[0] = max(seen[0], pos.get_value())
            return VGroup(*[Rectangle(width=.3, height=S*mi[i], stroke_width=0, fill_color=BLUE_, fill_opacity=1).move_to([xi(i), yb, 0], DOWN) for i in range(21) if i <= seen[0]+1e-6])
        bars = always_redraw(mk); mark = always_redraw(lambda: Triangle(color=LIME, fill_color=LIME, fill_opacity=1).scale(.16).move_to([xi(int(pos.get_value()+1e-6)), yb-.3, 0]))
        base = VGroup(Line([-5.5, yb, 0], [5.5, yb, 0], color=MUTED, stroke_width=2), *[Line([xi(i), yb, 0], [xi(i), yb-.1, 0], color=MUTED, stroke_width=2) for i in range(21)],
                      DashedLine([-5.5, yb+S/12, 0], [5.5, yb+S/12, 0], color=MUTED, stroke_width=2))
        bt = VGroup(T("no relation: 0.083", 22, MUTED).move_to([4.3, 1.5, 0]), T("misfit (sketch)", 22, MUTED).move_to([-4.6, 1.5, 0]), T("21 laser positions around the lock point (first cavity)", 24, MUTED).move_to([0, -2.95, 0]))
        best = VGroup(Rectangle(width=.3, height=S*mi[13], stroke_width=0, fill_color=TEAL, fill_opacity=1).move_to([xi(13), yb, 0], DOWN), Arrow([xi(13), -.55, 0], [xi(13), yb+.3, 0], buff=0, color=TEAL, stroke_width=4)).set_z_index(3)
        bl = T("smallest misfit: the laser stays here", 26, TEAL).move_to([2.0, -.2, 0])
        self.play(FadeIn(base), FadeIn(bt), run_time=.5); self.add(bars, mark)
        self.beat("So the chip steps the laser through twenty one positions around the lock point, | computes the misfit at each, and stays where it is smallest.",
                  RT(4.5, Go(pos, 20, rate_func=linear)), [RT(2, Go(pos, 13)), best, bl])
        self.stop(bars, mark); self.wipe()
        d = dat("p07_misfit.dat")                                             # results/billiard/pic_lock.txt
        g = graph(d["f"], d["mean"], w=5.6, h=3.6, color=BLUE_, xl="laser off the cavity (GHz)", yl="misfit", xr=(-60, 60), yr=(0, .12), nx=4, ny=4).move_to([-3.2, -.1, 0])
        band = Polygon(*[g.ax.c2p(x, y) for x, y in zip(d["f"], d["hi"])], *[g.ax.c2p(x, y) for x, y in reversed(list(zip(d["f"], d["lo"])))], stroke_width=0, fill_color=BLUE_, fill_opacity=.25)
        pts = curve(g, d["f"], d["mean"], BLUE_, dots=True)
        ok = Rectangle(width=g.ax.c2p(3, 0)[0]-g.ax.c2p(-3, 0)[0], height=3.6, stroke_width=0, fill_color=TEAL, fill_opacity=.35).move_to(g.ax.c2p(0, .06))
        l12 = DashedLine(g.ax.c2p(-60, 1/12), g.ax.c2p(60, 1/12), color=MUTED, stroke_width=2); t12 = T("0.083", 20, MUTED).next_to(g.ax.c2p(60, 1/12), RIGHT, .1)
        lo = DashedLine(g.ax.c2p(-60, .061), g.ax.c2p(60, .061), color=VIO, stroke_width=3); to = T("0.061", 20, VIO).next_to(g.ax.c2p(60, .061), RIGHT, .1)
        cp = T("eight simulated chips: mean (line), smallest to largest (band)", 22, MUTED).move_to([-3.2, -3.35, 0])
        cs = col(card("Within 3 GHz", "all 42 numbers return; misfit at most 0.015", w=4.4, color=TEAL, hs=26, bs=26), card("At 10 GHz", "wrong numbers in every chip; misfit at least 0.032", w=4.4, color=CORAL, hs=26, bs=26),
                 card("Helper data of another chip", "misfit at least 0.061", w=4.4, color=VIO, hs=26, bs=26), buff=.3).move_to([4.1, -.2, 0])
        self.beat("Here is the test on eight simulated chips. | Within three gigahertz, every chip returned all forty two numbers, with a misfit of at most zero point zero one five. | "
                  "At ten gigahertz every chip had wrong numbers. | "
                  "With the helper data of another chip the misfit was at least zero point zero six one.",
                  [band, g, pts, l12, t12, cp], [ok, cs[0]], cs[1], [lo, to, cs[2]])

    # ------------------------------------------------------------------ the count
    def count(self):
        self.sec("The count: 61 becomes 53")
        yb, sb = -2.45, 4.6/206
        def bar(x, v, color, name):
            b = Rectangle(width=1.0, height=sb*v, stroke_width=0, fill_color=color, fill_opacity=1).move_to([x, yb, 0], DOWN)
            return b, T(str(v), 30, color).next_to(b, UP, .12), T(name, 22, MUTED).move_to([x, yb-.3, 0])
        b0, n0, l0 = bar(-5.4, 206, GREY, "upper limit"); b1, n1, l1 = bar(-3.8, 61, BLUE_, "grid, model"); b2, n2, l2 = bar(-2.2, 53, TEAL, "grid, checked")
        n0.set_color(MUTED); base = Line([-6.2, yb, 0], [-1.4, yb, 0], color=MUTED, stroke_width=2); tt_ = T("bits of one cavity", 24, MUTED).move_to([-3.8, 2.9, 0]); foot = T(NOTE, 20, MUTED).move_to([-3.8, -3.45, 0])
        cw = card("A plain grid", "is a simple code; better codes can recover part of the difference", w=4.8).move_to([3.4, .8, 0])
        self.beat("Now the count. By the linear model, the grid keeps sixty one bits of min-entropy out of two hundred and six, with one nanometre of roughness and five in shape assumed. | "
                  "A plain grid is a simple code.",
                  [base, tt_, foot, GrowFromEdge(b0, DOWN), n0, l0, GrowFromEdge(b1, DOWN), n1, l1], cw)
        ct = T("linear model against 16 simulated chips (5 nm)", 24, MUTED).move_to([3.4, 2.85, 0])
        bm = Rectangle(width=3.3, height=.4, stroke_width=0, fill_color=BLUE_, fill_opacity=1).move_to([1.0, 2.1, 0], LEFT); bc = Rectangle(width=1.5, height=.4, stroke_width=0, fill_color=TEAL, fill_opacity=1).move_to([1.0, 1.55, 0], LEFT)
        pwl = VGroup(T("model: 2.2", 22, BLUE_).next_to(bm, RIGHT, .15), T("chips: 1", 22, TEAL).next_to(bc, RIGHT, .15), T("power of the change", 22, MUTED).move_to([2.1, 1.02, 0]))
        Xb = lambda v: 3.4+v; bw = bell(Xb, -1.55, 0, 1.3, 1.45, -3.2, 3.2, BLUE_); bn = bell(Xb, -1.55, 0, 1.3*.78, 1.45/.78, -3.2, 3.2, TEAL); bx = Line([.2, -1.55, 0], [6.6, -1.55, 0], color=MUTED, stroke_width=1.5)
        sp = T("spread where the shape counts: chips 0.78 of the model", 22, MUTED).move_to([3.4, -1.95, 0]); fin = T("the smaller spread in each direction: 53 bits", 26, TEAL).move_to([3.4, -2.75, 0])
        self.beat("The model was checked against sixteen chips simulated with errors of five nanometres. It has two point two times the power of their real change, | "
                  "and where the shape counts they spread only zero point seven eight times as far. | Counting the smaller spread leaves fifty three bits: still an estimate.",
                  [FadeOut(cw), FadeIn(VGroup(ct, bm, bc, pwl))], [bx, RT(2, Create(bw)), RT(2, Create(bn)), sp], [GrowFromEdge(b2, DOWN), n2, l2, fin])
        y192 = yb+sb*192; l192 = DashedLine([-6.2, y192, 0], [-1.2, y192, 0], color=GOLD, stroke_width=3); t192 = T("needed: 192", 28, GOLD).next_to(l192, RIGHT, .15)
        s192 = T("128 for the key + 64 in reserve for the hash (a design rule)", 22, MUTED, w=3.2).next_to(t192, DOWN, .2, aligned_edge=LEFT)
        quad = VGroup(*[Table(a=.62, r=.76, c=[3.9+dx, -.3+dy, 0], w=3) for dx in (-.85, .85) for dy in (.8, -.8)]); tf = T("so the chip has four cavities", 28, TEAL).move_to([3.9, -2.5, 0])
        self.beat("A key of one hundred and twenty eight bits needs sixty four more before the hash, by a design rule: one hundred and ninety two. | One cavity is far below. So the chip has four.",
                  [FadeOut(VGroup(ct, bm, bc, pwl, bx, bw, bn, sp, fin)), Create(l192), FadeIn(t192), FadeIn(s192)], [Indicate(b2, color=CORAL), quad, tf])

    # ------------------------------------------------------------------ four cavities
    def four(self):
        self.sec("Four cavities")
        yb, sb, w = -2.2, 4.2/246, 1.2
        def bar(x, v, color, a, b):
            r = Rectangle(width=w, height=sb*v, stroke_width=0, fill_color=color, fill_opacity=1).move_to([x, yb, 0], DOWN)
            return r, T(str(v), 30, color).next_to(r, UP, .1), col(T(a, 22, MUTED), T(b, 22, MUTED), buff=.08, edge=ORIGIN).move_to([x, yb-.45, 0])
        b0, n0, l0 = bar(-5.1, 53, TEAL, "one", "cavity"); b1, n1, l1 = bar(-2.9, 212, TEAL, "four cavities,", "shapes differ"); b2, n2, l2 = bar(-.7, 91, CORAL, "four cavities,", "same shape")
        gh = DashedVMobject(Rectangle(width=w, height=sb*246, color=MUTED, stroke_width=2).move_to([-2.9, yb, 0], DOWN), num_dashes=50); gl = T("model alone: 246", 20, MUTED).next_to(gh, UP, .1)
        base = Line([-6.0, yb, 0], [.3, yb, 0], color=MUTED, stroke_width=2); y192 = yb+sb*192
        l192 = DashedLine([-6.0, y192, 0], [.3, y192, 0], color=GOLD, stroke_width=3).set_z_index(3); t192 = T("192", 26, GOLD).next_to(l192, RIGHT, .12); foot = T(NOTE, 20, MUTED).move_to([-2.9, -3.5, 0])
        ctr = [np.array([4.5+dx, .55+dy, 0.]) for dy in (.9, -.9) for dx in (-.95, .95)]
        ic = VGroup(*[shape(c, .7, k+1, e=.04, w=3, dots=False) for k, c in enumerate(ctr)]); ic2 = VGroup(*[shape(c, .7, 1, e=.04, w=3, dots=False) for c in ctr])
        ca = T("shape errors independent", 24, TEAL).move_to([4.5, -1.6, 0]); cb = T("a mask error: one shape, four times", 24, CORAL).move_to([4.5, -1.6, 0])
        fin = T("which case holds must be measured on real chips", 24, w=4.4).move_to([4.5, -2.6, 0])
        self.beat("Are four cavities four times as good? Only if their errors are independent. Roughness is. | "
                  "If the shapes differ too, four cavities hold two hundred and twelve bits, under the same assumptions: just above the line.",
                  [base, b0, n0, l0, l192, t192, foot, ic, ca], [GrowFromEdge(b1, DOWN), n1, l1, gh, gl])
        self.beat("But a mask error can give all four the same shape, and then the shape counts once. | That leaves ninety one bits: too few. | "
                  "Both counts are simulated, with assumed errors. Which case holds must be measured on real chips.",
                  [Transform(ic, ic2), FadeOut(ca), FadeIn(cb)], [GrowFromEdge(b2, DOWN), n2, l2], fin)

    # ------------------------------------------------------------------ reading one cavity among four
    def reading(self):
        self.sec("Reading one cavity among four")
        CK, ck = np.array([-3.6, -.6, 0.]), .66
        cc = lambda p, j: CK+np.array([(j-3.5)*ck, (3-p)*ck, 0.]); ph = lambda p, j: PI if p == 0 else 2*PI*p*j/7
        circ = VGroup(*[Circle(.24, color=GREY, stroke_width=1.5).move_to(cc(p, j)) for p in range(7) for j in range(1, 7)])
        def hand(p, j): e = cc(p, j)+.24*np.array([math.cos(ph(p, j)), math.sin(ph(p, j)), 0.]); c = GOLD if p == 0 else BLUE_; return VGroup(Line(cc(p, j), e, color=c, stroke_width=3.5), Dot(e, radius=.05, color=c))
        hands = VGroup(*[hand(p, j) for p in range(7) for j in range(1, 7)])
        lab = VGroup(*[M(str(j), size=26, color=MUTED).move_to(cc(0, j)+UP*.5) for j in range(1, 7)], *[M(str(p), size=26, color=MUTED).move_to(cc(p, 1)+LEFT*.55) for p in range(7)],
                     T("shifter $j$", 24, MUTED).move_to([CK[0], cc(0, 1)[1]+.98, 0]), T("setting $p$", 24, MUTED).rotate(PI/2).move_to([cc(0, 1)[0]-1.05, CK[1], 0]))
        hx = [np.array([1.6, 2.3-.85*i, 0.]) for i in range(4)]; rb = box(T("10 receivers", 24), MUTED, buff=.2).move_to([5.3, 1.0, 0])
        sk = VGroup(*[Line(h+RIGHT*.4, rb.get_left(), color=GOLD if i == 1 else GREY, stroke_width=3 if i == 1 else 2) for i, h in enumerate(hx)],
                    *[Table(a=.34, r=.76, c=h, w=2.5, wall=GOLD if i == 1 else GREY) for i, h in enumerate(hx)], rb)
        fm = col(M(r"\varphi_{0j}=\pi", size=36), M(r"\varphi_{pj}=\frac{2\pi\,p\,j}{7}\quad(p=1,\dots,6)", size=36), buff=.35, edge=ORIGIN).move_to([3.6, -2.2, 0])
        self.beat("Last: all four cavities shine on the same ten receivers. To read one, the chip sets its six phase shifters in seven ways. | "
                  "In setting p, shifter j gets p times j sevenths of a turn.",
                  [circ, lab, sk], [RT(4, LaggedStart(*[FadeIn(h) for h in hands], lag_ratio=.04)), fm])
        self.add(hands)
        om = np.exp(2j*PI/7); wts = [-1.4]+[om**(-p)+.4 for p in range(1, 7)]; O = np.array([4.4, 1.6, 0.]); P = [O]
        for z in wts: P.append(P[-1]+1.3*np.array([z.real, z.imag, 0.]))
        path = VGroup(*[Arrow(P[k], P[k+1], buff=0, color=PAL[k], stroke_width=4, max_tip_length_to_length_ratio=.18) for k in range(7)]); od = Dot(O, radius=.09, color=INK).set_z_index(3)
        eq = M(r"H_{\cdot j}=\frac17\sum_{p=0}^{6} w_{pj}\,y_p", size=36).move_to([3.3, 2.6, 0])
        wl = T("the seven weights of one column, head to tail: they close", 22, MUTED, w=2.0).move_to([5.75, .2, 0])
        cd = card("Drops out", "all that is constant: the light of the other three cavities, the offsets of the converters", w=5.0, color=TEAL, bs=26).move_to([3.6, -2.5, 0])
        self.beat("The seven readings are added with weights that add up to zero in each column. | "
                  "So all that is constant drops out: the light of the other cavities and the converter offsets.",
                  [FadeOut(VGroup(sk, fm)), FadeIn(eq), FadeIn(od), RT(3.5, LaggedStart(*[GrowArrow(a) for a in path], lag_ratio=.6)), FadeIn(wl)], cd)
        rows = [["$p$", "phases, in sevenths of a turn", "sum"], ["0", r"3.5\ \ 3.5\ \ 3.5\ \ 3.5\ \ 3.5\ \ 3.5", "21"]]+[[str(p), r"\ \ \ ".join(str(p*j % 7) for j in range(1, 7)), "21"] for p in range(1, 7)]
        tab = grid(rows, size=24).move_to([3.4, .75, 0])
        pp = pill("every setting: the same total heater power", TEAL, 24).move_to([3.4, -2.0, 0]); cv = T("the heat still moves between the six heaters", 22, MUTED).move_to([3.4, -2.8, 0])
        self.beat("And because seven is prime, each setting uses the same six phases in another order. | "
                  "So every setting draws the same heater power, and the chip neither warms nor cools while it is read.",
                  [FadeOut(VGroup(eq, od, path, wl, cd)), FadeIn(tab)], [pp, cv])
