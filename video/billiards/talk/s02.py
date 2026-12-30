"""Part 2. Billiards: the mathematics.  Reflection law, Birkhoff coordinates and the invariant measure, mean free path,
the empty hexagon (unfolding; aperiodic is not random), Sinai's disc, Lyapunov exponent and entropy, the status of ergodicity.
Numbers: facts.md part 2, LaTeX/billiards_pic.tex (Section "Part 1: Mathematics of the Billiard"), LaTeX/billiards_tab_lyap.tex, data/billiards_lyap.dat.
The ray pictures, the dots in the (u, p) square and the two-ray distances are computed here with trace() and birkhoff() of common.py."""
from common import *

CL = [BLUE_, CORAL, TEAL, VIO, LIME, "#F29BC3"]          # the six orientations of the unfolded copies
X0, Y0 = -0.2, -S3/2+1e-9                                # the start used in part 0 and 1: on the bottom wall

# ---------------- helpers of this part (geometry in table coordinates, side 1) ----------------
def pt(x, y): return np.array([x, y, 0.0])
def cum(pts):
    """points of an orbit as an array, and the path length at each of them"""
    P = np.array([q[:2] for q in pts], float); return P, np.concatenate([[0.], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))])
def upto(pts, s):
    """the orbit up to path length s"""
    P, c = cum(pts); i = int(np.searchsorted(c, s, side="right"))-1
    if i >= len(P)-1: return [tuple(p) for p in P]
    Q = P[i]+(P[i+1]-P[i])*(s-c[i])/(c[i+1]-c[i]); return [tuple(p) for p in P[:i+1]]+[tuple(Q)]
def even(pts, ds=.03):
    """the same polygon with points every ds: Create(..., rate_func=linear) then draws it at constant speed"""
    P, c = cum(pts); out = [tuple(P[0])]
    for i in range(len(P)-1):
        n = max(1, int(math.ceil((c[i+1]-c[i])/ds))); out += [tuple(P[i]+(P[i+1]-P[i])*k/n) for k in range(1, n+1)]
    return out
def sep(A, B, ts):
    """distance of two orbits after equal path lengths ts"""
    out = []
    for X in (A, B):
        P, c = cum(X); i = np.clip(np.searchsorted(c, ts, side="right")-1, 0, len(P)-2); f = np.clip((np.asarray(ts)-c[i])/(c[i+1]-c[i]), 0, 1)[:, None]; out.append(P[i]+(P[i+1]-P[i])*f)
    return [float(v) for v in np.linalg.norm(out[0]-out[1], axis=1)]
def wall_of(P):
    V = hexv(); return min(range(6), key=lambda k: abs((V[(k+1) % 6][0]-V[k][0])*(P[1]-V[k][1])-(V[(k+1) % 6][1]-V[k][1])*(P[0]-V[k][0])))
def unfold(pts):
    """mirror copies for an orbit of the empty hexagon: copy j is x -> A x + b; leg j of the orbit, drawn in copy j, continues leg j-1 as a straight line"""
    V = hexv(); A = np.eye(2); b = np.zeros(2); out = [(A, b)]
    for q in pts[1:-1]:
        k = wall_of(q); a0 = V[k][:2]; e = V[(k+1) % 6][:2]-a0; e = e/np.linalg.norm(e); R = 2*np.outer(e, e)-np.eye(2)      # mirror in wall k: x -> R (x - a0) + a0
        b = A @ (a0-R @ a0)+b; A = A @ R; out.append((A, b))
    return out
STAR = [(1, 1), (-1, 1), (-1, -1), (1, -1)]                 # a table whose walls all curve inwards: the space between four discs
def star_pts(R=1.05, n=24):
    x = 1-math.sqrt(R*R-1); V = [(x, 0), (0, x), (-x, 0), (0, -x)]; out = []
    for k, (cx, cy) in enumerate(STAR):
        a0 = math.atan2(V[k][1]-cy, V[k][0]-cx); a1 = math.atan2(V[(k+1) % 4][1]-cy, V[(k+1) % 4][0]-cx); d = (a1-a0+PI) % TAU-PI
        out += [(cx+R*math.cos(a0+d*i/n), cy+R*math.sin(a0+d*i/n)) for i in range(n)]
    return out
def trace_star(x, y, th, n, R=1.05):
    P = np.array([x, y], float); d = np.array([math.cos(th), math.sin(th)]); out = [(x, y)]
    for _ in range(n):
        best = (1e9, None)
        for c in STAR:
            c = np.array(c, float); b = (P-c) @ d; q = b*b-((P-c) @ (P-c)-R*R)
            if q > 0 and 1e-9 < -b-math.sqrt(q) < best[0]: best = (-b-math.sqrt(q), c)
        t, c = best
        if c is None: break
        P = P+t*d; nrm = (P-c)/R; d = d-2*(d @ nrm)*nrm; d = d/math.hypot(*d); out.append((P[0], P[1]))
    return out
def ell(r): return PI*(1.5*S3-PI*r*r)/(6+2*PI*r)             # mean free path, hexagon of side 1 with a disc of radius r (the paper's eq. 1)

# ---------------- drawing helpers ----------------
def grow(tb, pts, s, **k): return always_redraw(lambda: tb.path(upto(pts, max(s.get_value(), 1e-6)), **k))
def head(tb, pts, s, color=INK, rad=.07): return always_redraw(lambda: Dot(tb.p(*upto(pts, max(s.get_value(), 1e-6))[-1]), radius=rad, color=color))
def par(total, *anims): return RT(total, AnimationGroup(*anims))      # animations with their own run times, side by side
def fin(m, rt=.6): return FadeIn(m, run_time=rt)
def bare(g):
    """take the curve out of a graph() (it is the last member before the labels) and return it, to draw it later or piece by piece"""
    c = g[-2]; g.remove(c); return c
def upsquare(w=3.6, c=ORIGIN, fs=22):
    """the square of Birkhoff coordinates; .at(u, p) is the frame point"""
    sq = Rectangle(width=w, height=w, stroke_color=MUTED, stroke_width=2, fill_color=PANEL, fill_opacity=1).move_to(c)
    g = VGroup(sq); o = sq.get_corner(DL); g.at = lambda u, p: o+RIGHT*w*u+UP*w*(p+1)/2
    g.add(Line(g.at(0, 0), g.at(1, 0), color=MUTED, stroke_width=1, stroke_opacity=.5),
          T("0", fs, MUTED).next_to(g.at(0, -1), DOWN, .12), T("1", fs, MUTED).next_to(g.at(1, -1), DOWN, .12), M("u", size=fs+12).next_to(g.at(.5, -1), DOWN, .15),
          T("$-1$", fs, MUTED).next_to(g.at(0, -1), LEFT, .12), T("1", fs, MUTED).next_to(g.at(0, 1), LEFT, .12), M("p", size=fs+12).next_to(g.at(0, 0), LEFT, .15))
    return g
def bars(cnt, base, along, up, width, hmax, color, scale=None):
    """histogram bars: bar k stands on base + along*(k+1/2)*width and grows in direction `up`; returns the bars and the scale used"""
    sc = scale or hmax/max(cnt); g = VGroup()
    for k, v in enumerate(cnt):
        h = max(sc*v, 1e-3); r = Rectangle(width=.86*width if abs(up[1]) > .5 else h, height=h if abs(up[1]) > .5 else .86*width, stroke_width=0, fill_color=color, fill_opacity=.85)
        g.add(r.move_to(base+along*(k+.5)*width+up*h/2))
    return g, sc


class S02(Talk):
    num, title, sub = 2, "Billiards: the mathematics", "one rule, two coordinates, and what a disc changes"
    def construct(self):
        self.opening("Part one promised a key from chaos. Here is the mathematics behind it: the rule of the billiard, the coordinates in which to look at it, "
                     "and what a disc in the middle changes. At the end, one number measures the chaos.")
        self.rule(); self.birk(); self.mfp(); self.empty(); self.sinai(); self.lyap(); self.ergo()
        self.closing("The billiard has one rule; in Birkhoff coordinates it keeps area, so an ergodic orbit gives uniform numbers. | "
                     "Without the disc, almost every orbit never repeats, yet neighbours separate only linearly: aperiodic is not random. | "
                     "The disc makes them separate exponentially: in our table at zero point five five per collision, or zero point seven nine bits. | "
                     "And ergodicity of this table is a conjecture with an argument, not a theorem. How large the disc must be is the question of the next part.",
                     r"One rule. In Birkhoff coordinates $(u,p)$ the map keeps area: an ergodic orbit gives uniform $u$ and $p$.",
                     r"Empty hexagon: almost every orbit is aperiodic, yet neighbours separate only linearly. Aperiodic is not random.",
                     r"The disc brings exponential separation: for $r=0.76\,a$, 0.547 per collision, or 0.79 bits.",
                     r"Ergodicity of this table: a conjecture with a supporting argument, not a theorem.")

    def still(self, *ms):
        for m in ms: m.clear_updaters()

    # ------------------------------------------------------------------ the reflection law
    def rule(self):
        self.sec("One rule")
        O = pt(-3.5, -1.8); th = 40*DEGREES; L = 4.0; ei = pt(-math.sin(th), math.cos(th)); eo = pt(math.sin(th), math.cos(th))
        wall = Line(O+LEFT*2.9, O+RIGHT*2.9, color=GOLD, stroke_width=6); body = Rectangle(width=5.8, height=.4, stroke_width=0, fill_color=PANEL, fill_opacity=1).next_to(wall, DOWN, buff=0)
        wl = T("wall", 22, GOLD).next_to(body, DOWN, .12)
        rin = Arrow(O+L*ei, O, buff=0, color=BLUE_, stroke_width=5, max_tip_length_to_length_ratio=.06); rout = Arrow(O, O+L*eo, buff=0, color=BLUE_, stroke_width=5, max_tip_length_to_length_ratio=.06)
        nrm = DashedLine(O, O+UP*3.5, color=MUTED, stroke_width=2.5); ln = T("normal", 22, MUTED).next_to(nrm, UP, .1)
        a1 = Arc(radius=1.2, start_angle=PI/2, angle=th, arc_center=O, color=CORAL, stroke_width=4); a2 = Arc(radius=1.2, start_angle=PI/2, angle=-th, arc_center=O, color=CORAL, stroke_width=4)
        l1 = M(r"\theta", size=40, color=CORAL).move_to(O+1.6*pt(-math.sin(th/2), math.cos(th/2))); l2 = M(r"\theta", size=40, color=CORAL).move_to(O+1.6*pt(math.sin(th/2), math.cos(th/2)))
        t1 = T("straight flight, speed one", 30); t2 = T("angle of reflection $=$ angle of incidence", 30); t3 = T("no friction, no spin: the speed stays", 30, MUTED)
        col(t1, t2, t3, buff=.55).move_to(pt(3.5, .1))
        self.beat("A point moves in a straight line, with speed one. | When it meets a wall, it is reflected, | and the angle of reflection equals the angle of incidence, "
                  "both measured from the normal to the wall. | No friction, no spin. This one rule is all the physics of the billiard.",
                  [wall, body, wl, GrowArrow(rin), t1], [GrowArrow(rout)], [Create(nrm), ln, Create(a1), Create(a2), l1, l2, t2], [t3])
        self.wipe()
        tb = Table(a=2.7, r=0.76, c=pt(-3.2, -.35)); o = tb.path(even(trace(X0, Y0, 1.2, 36, 0.76)))
        la = M("a", size=38, color=GOLD).next_to(tb.p(0, -S3/2), DOWN, .15); lr = Line(tb.p(0, 0), tb.p(.76*math.cos(.6), .76*math.sin(.6)), color=MUTED, stroke_width=2.5)
        lrl = M("r", size=38, color=MUTED).next_to(lr.get_center(), UL, .08)
        tx_ = col(T("regular hexagon, side $a$", 30), T("a disc in the middle, radius $r$", 30), T(r"lengths in units of the side: $a=1$", 26, MUTED), buff=.45).move_to(pt(3.6, .3))
        self.beat("The table of the paper is a regular hexagon with a disc in the middle. | The point bounces off the six walls and off the disc, and never comes to rest.",
                  [tb, la, lr, lrl, tx_], RT(8, Create(o, rate_func=linear)))

    # ------------------------------------------------------------------ Birkhoff coordinates and the invariant measure
    def birk(self):
        self.sec("Birkhoff coordinates")
        tb = Table(a=2.4, r=0.4, c=pt(-3.9, -.75)); pts = trace(X0, Y0, 1.2, 60, 0.4); P, c = cum(pts)
        idx = [i for i in range(1, len(pts)-1) if pts[i][2] == "w"]; B = birkhoff(pts)
        k6 = next(i for i in range(3, 40) if pts[i][2] == "w" and wall_of(pts[i]) == 1); u6, p6 = B[idx.index(k6)]      # a collision with the top wall
        s = ValueTracker(0); line = grow(tb, pts, s); ball = head(tb, pts, s)
        self.play(FadeIn(tb), run_time=.5); self.add(line, ball)
        Hf = tb.p(*pts[k6][:2]); d6 = P[k6+1]-P[k6]; d6 = d6/np.linalg.norm(d6); an = math.atan2(d6[1], d6[0]); da = (an+PI/2+PI) % TAU-PI
        uarc = tb.path([(1, 0), (.5, S3/2), pts[k6]], color=TEAL, w=8); c0 = Dot(tb.p(1, 0), radius=.08, color=TEAL); lab0 = T("$u=0$", 24, TEAL).next_to(tb.p(1, 0), RIGHT, .15)
        labu = M("u", size=40, color=TEAL).next_to(tb.p(.78, .5), RIGHT, .2)
        nl = DashedLine(Hf, Hf+DOWN*1.05, color=MUTED, stroke_width=2.5); outa = Arrow(Hf, Hf+1.4*pt(d6[0], d6[1]), buff=0, color=BLUE_, stroke_width=4, max_tip_length_to_length_ratio=.12)
        arcm = Arc(radius=.6, start_angle=-PI/2, angle=da, arc_center=Hf, color=CORAL, stroke_width=4); lth = M(r"\theta", size=32, color=CORAL).move_to(Hf+.95*pt(math.cos(-PI/2+da/2), math.sin(-PI/2+da/2)))
        du = M(r"u=\frac{\text{distance along the wall}}{\text{perimeter}}\ \in[0,1)", size=34); dp = M(r"p=\sin\theta\ \in(-1,1)", size=34); defs = col(du, dp, buff=.3).move_to(pt(2.9, 2.45))
        sq = upsquare(3.4, pt(3.4, -1.2)); dot0 = Dot(sq.at(u6, p6), radius=.09, color=CORAL)
        gu = DashedLine(sq.at(u6, -1), sq.at(u6, p6), color=TEAL, stroke_width=2); gp = DashedLine(sq.at(0, p6), sq.at(u6, p6), color=CORAL, stroke_width=2)
        self.beat("We do not need the whole path. Two numbers at each collision with the wall are enough. | "
                  "The first says where: the distance along the wall from a fixed corner, divided by the perimeter. It is called u, and lies between zero and one. | "
                  "The second says in which direction the point leaves: the sine of the angle to the normal. It is called p, between minus one and plus one. | "
                  "So one collision is one dot in a square.",
                  RT(5, s.animate(rate_func=linear).set_value(c[k6])), [Create(uarc), c0, lab0, labu, du], [Create(nl), GrowArrow(outa), Create(arcm), lth, dp], [sq, gu, gp, dot0])
        mp = col(T(r"Birkhoff coordinates $(u,p)$", 32, GOLD), M(r"T:\ (u,p)\ \mapsto\ (u',p')", size=38), buff=.3).move_to(pt(2.9, 2.45))
        early = VGroup(*[Dot(sq.at(u, p), radius=.06, color=CORAL) for i, (u, p) in zip(idx, B) if i < k6])
        live = always_redraw(lambda: VGroup(*[Dot(sq.at(u, p), radius=.06, color=CORAL) for i, (u, p) in zip(idx, B) if k6 < i and c[i] <= s.get_value()+1e-9])); self.add(live)
        self.beat("These are the Birkhoff coordinates. With them the billiard becomes a map from one dot to the next. | "
                  "Each time the point on the left meets a wall, the square on the right gets one more dot. "
                  "Collisions with the disc are not recorded; they act between two dots.",
                  [FadeOut(VGroup(uarc, c0, lab0, labu, nl, outa, arcm, lth, gu, gp, defs)), mp, early], RT(12, s.animate(rate_func=linear).set_value(c[32])))
        self.still(line, ball, live); self.wipe()
        # the table of the paper: 3000 collisions fill the square; histograms from a longer orbit
        tb2 = Table(a=2.2, r=0.76, c=pt(-4.4, -.8)); big = trace(X0, Y0, 1.2, 40000, 0.76); B2 = birkhoff(big); U = np.array([b[0] for b in B2]); Pp = np.array([b[1] for b in B2])
        orb = tb2.path(big[:160], w=1.3, op=.7); sq2 = upsquare(3.5, pt(1.0, -1.1)); D = VGroup(*[Dot(sq2.at(u, p), radius=.022, color=CORAL) for u, p in B2[:3000]])
        cap = T("dots: 3000 collisions with the wall; bars: %d" % len(B2), 20, MUTED).next_to(tb2, DOWN, .3)
        meas = col(T("the map keeps area", 30, GOLD), M(r"T\ \text{preserves}\ \tfrac12\,du\,dp", size=38), buff=.25).move_to(pt(1.0, 2.55))
        w = 3.5/12; cu = np.histogram(U, 12, (0, 1))[0]; cp = np.histogram(Pp, 12, (-1, 1))[0]; h0 = .6*12/len(B2)
        bu, _ = bars(cu, sq2.at(0, 1)+UP*.1, RIGHT, UP, w, 0, TEAL, h0); bp, _ = bars(cp, sq2.at(1, -1)+RIGHT*.1, UP, RIGHT, w, 0, BLUE_, h0)
        lu = DashedLine(sq2.at(0, 1)+UP*.7, sq2.at(1, 1)+UP*.7, color=INK, stroke_width=1.5); lp = DashedLine(sq2.at(1, -1)+RIGHT*.7, sq2.at(1, 1)+RIGHT*.7, color=INK, stroke_width=1.5)
        lun = T("uniform", 20, MUTED).next_to(lu, RIGHT, .12)
        self.play(FadeIn(tb2), FadeIn(orb), FadeIn(sq2), FadeIn(cap), run_time=.6)
        self.beat("Now the table of the paper, and three thousand collisions with the wall. The dots fill the square evenly. | "
                  "The map keeps area: a patch of the square may be stretched and folded, but its area stays the same. | "
                  "So if the motion is ergodic, which means that one orbit visits every part of the square in proportion to its area, then u is uniform and p is uniform, without any correction.",
                  RT(9, ShowIncreasingSubsets(D, rate_func=linear)), [meas], [*[GrowFromEdge(b, DOWN) for b in bu], *[GrowFromEdge(b, LEFT) for b in bp], Create(lu), Create(lp), lun])
        # the angle itself
        ct = np.histogram(np.arcsin(np.clip(Pp, -1, 1)), 12, (-PI/2, PI/2))[0]; pb = pt(4.3, -2.85); wt = 2.4/12; bt, sc = bars(ct, pb, RIGHT, UP, wt, 2.5, VIO)
        env = VMobject(color=INK, stroke_width=2).set_points_smoothly([pb+RIGHT*2.4*(x+PI/2)/PI+UP*sc*len(B2)*(PI/12)*math.cos(x)/2 for x in np.linspace(-PI/2, PI/2, 41)])
        base = Line(pb, pb+RIGHT*2.4, color=MUTED, stroke_width=2); tk = VGroup(T(r"$-90^\circ$", 20, MUTED).next_to(pb, DOWN, .12), T(r"$90^\circ$", 20, MUTED).next_to(pb+RIGHT*2.4, DOWN, .12), M(r"\theta", size=32).next_to(pb+RIGHT*1.2, DOWN, .12))
        tt_ = T(r"the angle $\theta$ itself is not uniform", 24, CORAL, w=2.7).move_to(pt(5.55, .45)); post = card("The poster of 2018", "read its numbers in these coordinates", w=2.7, hs=24, bs=22).move_to(pt(5.3, 2.5))
        self.beat("The angle itself is not uniform: directions near the normal are common, grazing ones are rare. Only its sine is evenly spread. | "
                  "That is why the poster of twenty eighteen read its numbers in these coordinates.",
                  [base, tk, tt_, *[GrowFromEdge(b, DOWN) for b in bt], Create(env)], [post])

    # ------------------------------------------------------------------ mean free path
    def mfp(self):
        self.sec("How far between two collisions")
        a = 2.2; tb = Table(a=a, r=0, c=pt(-4.3, -.2)); rv = ValueTracker(0)
        disc = always_redraw(lambda: Circle(max(rv.get_value(), 1e-3)*a, color=GOLD, stroke_width=4, fill_color=BG, fill_opacity=1).move_to(tb.c))
        b0 = pt(-6.4, -2.75); bar = always_redraw(lambda: Line(b0, b0+RIGHT*a*ell(rv.get_value()), color=BLUE_, stroke_width=8)); barl = T("mean free path, drawn to scale", 22, MUTED).next_to(b0, DOWN, .2, aligned_edge=LEFT)
        o0 = tb.path(even(trace(-.5, Y0, 1.25, 10, 0)), w=2); o76 = tb.path(even(trace(X0, Y0, 1.2, 44, 0.76)), w=2)
        f = M(r"\bar\ell=\frac{\pi\times\text{free area}}{\text{boundary}}=\frac{\pi\,(A-\pi r^2)}{L+2\pi r}", size=36).move_to(pt(2.7, 2.7))
        sub = T(r"hexagon of side 1: $A=\tfrac32\sqrt3$, $L=6$", 24, MUTED).next_to(f, DOWN, .25)
        rs = [i*.84/60 for i in range(61)]; g = graph(rs, [ell(r) for r in rs], w=4.6, h=2.5, xl="radius of the disc $r$", yl="mean free path", xr=(0, 1), yr=(0, 1.5)).move_to(pt(3.2, -1.15))
        md = always_redraw(lambda: Dot(g.ax.c2p(rv.get_value(), ell(rv.get_value())), radius=.09, color=CORAL))
        n0 = T("1.36", 26).next_to(g.ax.c2p(0, 1.3603), UR, .1); n1 = T("0.228", 26, CORAL).next_to(g.ax.c2p(.76, .2284), UR, .12)
        ok = pill(r"simulation: within $2\times10^{-4}$ of the formula", TEAL, 22).move_to(pt(-4.3, 2.55))
        self.play(FadeIn(tb), run_time=.5); self.add(disc)
        self.beat("How far does the point fly between two collisions, on average? There is an exact formula. | "
                  "Take pi times the free area of the table, and divide by the length of its boundary: the six walls and the circle of the disc. | "
                  "For the empty hexagon this gives one point three six sides. | "
                  "At a radius of zero point seven six the mean path is zero point two three sides: collisions come about six times as often. | "
                  "The simulation of the paper agrees to two parts in ten thousand.",
                  None, [f, sub], par(3, fin(g), fin(n0), fin(barl), fin(bar, .1), fin(md, .1), Create(o0, run_time=3, rate_func=linear)),
                  par(6, FadeOut(o0, run_time=.5), rv.animate(run_time=4.5).set_value(.76), FadeIn(n1, run_time=5, rate_func=squish_rate_func(smooth, .85, 1)), Create(o76, run_time=6, rate_func=squish_rate_func(linear, .75, 1))), [ok])
        self.still(disc, bar, md)

    # ------------------------------------------------------------------ the empty hexagon
    def empty(self):
        self.sec("The empty hexagon")
        tb = Table(a=1.45, r=0, c=pt(-5.0, 1.55)); th = 0.12; pts = trace(-0.7, -0.1, th, 9, 0.0); P, c = cum(pts); G = unfold(pts); n = len(G); d0 = np.array([math.cos(th), math.sin(th)])
        keys = []; cl = []
        for A, b in G:
            k = tuple(np.round(A, 3).ravel()+0.0)
            if k not in keys: keys.append(k)
            cl.append(keys.index(k))
        V = [v[:2] for v in hexv()]; Q = np.array([A @ v+b for A, b in G for v in V]); lo, hi = Q.min(0), Q.max(0); asz = min(13.2/(hi[0]-lo[0]), 2.9/(hi[1]-lo[1])); mid = (lo+hi)/2
        fS = lambda q: pt(0, -2.3)+asz*pt(q[0]-mid[0], q[1]-mid[1])
        FM = [(.5, -.64), (.5, -.3), (.7, -.3), (.5, -.3), (.5, -.46), (.65, -.46)]        # a letter F: shows which copies are mirror images
        s = ValueTracker(0); vis = ValueTracker(0)
        def cell(j, op):
            A, b = G[j]; m = Polygon(*[fS(A @ v+b) for v in V], color=GOLD, stroke_width=2, stroke_opacity=op, fill_color=CL[cl[j] % 6], fill_opacity=.3*op)
            return VGroup(m, VMobject(color=CL[cl[j] % 6], stroke_width=3, stroke_opacity=op).set_points_as_corners([fS(A @ np.array(q)+b) for q in FM]))
        cells = always_redraw(lambda: VGroup(*[cell(j, vis.get_value()*min(1, (1 if j == 0 else 0)+max(0, s.get_value()-c[j])/.4)) for j in range(n) if j == 0 or s.get_value() > c[j]]))
        def legsf():
            Uu = upto(pts, max(s.get_value(), 1e-6)); return VGroup(*[Line(tb.p(*Uu[j]), tb.p(*Uu[j+1]), color=CL[cl[j] % 6], stroke_width=3.5) for j in range(len(Uu)-1) if math.hypot(Uu[j+1][0]-Uu[j][0], Uu[j+1][1]-Uu[j][1]) > 1e-5])
        legs = always_redraw(legsf); sline = always_redraw(lambda: Line(fS(P[0]), fS(P[0]+max(s.get_value(), 1e-3)*d0), color=INK, stroke_width=3))
        b1 = always_redraw(lambda: Dot(tb.p(*upto(pts, max(s.get_value(), 1e-6))[-1]), radius=.07, color=INK, fill_opacity=vis.get_value()))
        b2 = always_redraw(lambda: Dot(fS(P[0]+s.get_value()*d0), radius=.07, color=INK, fill_opacity=vis.get_value()))
        Fm = VMobject(color=CL[0], stroke_width=3).set_points_as_corners([tb.p(*q) for q in FM])
        cardU = card("Unfolding", "Do not reflect the path. Reflect the table: the orbit becomes one straight line.", w=3.5, hs=28, bs=26).move_to(pt(1.1, 1.7))
        self.play(FadeIn(tb), FadeIn(Fm), run_time=.5); self.add(cells, sline, legs, b1, b2)
        self.beat("First take the disc away. | Then there is a trick: do not reflect the path at the wall. Reflect the table, and let the path run straight on into the mirror image. | "
                  "Wall after wall, the orbit becomes one straight line across a pavement of hexagons. "
                  "The folded path above and the straight line below are the same orbit.",
                  [vis.animate.set_value(1)], [cardU], RT(11, s.animate(rate_func=linear).set_value(c[-1])))
        # the six orientations and what they mean for p
        E = [np.array(k).reshape(2, 2).T @ d0 for k in keys]; rc = pt(-2.3, 1.75)
        rose = VGroup(*[Arrow(rc, rc+.95*pt(e[0], e[1]), buff=0, color=CL[k % 6], stroke_width=4, max_tip_length_to_length_ratio=.22) for k, e in enumerate(E)]); lrose = T("six directions", 24, CORAL).next_to(rc+DOWN*.95, DOWN, .15)
        sqE = upsquare(2.2, pt(5.3, 1.45), 20); long = trace(-0.7, -0.1, th, 500, 0.0); dE = VGroup(*[Dot(sqE.at(u, p), radius=.025, color=CORAL) for u, p in birkhoff(long)]); lp = T("six values of $p$", 24, CORAL).next_to(sqE[0], UP, .15)
        self.beat("The copies come in only six orientations: the six colours. | So the folded orbit can take only six directions; all legs of one colour are parallel. | "
                  "For a source of numbers this is poor: | the coordinate p takes the same six values, again and again.",
                  None, [*[GrowArrow(x) for x in rose], lrose], [sqE, lp], RT(4, ShowIncreasingSubsets(dE, rate_func=linear)))
        self.still(cells, legs, sline, b1, b2); self.wipe()
        # Veech: two kinds of directions
        hx = lambda k: Polygon(*[pt(-6.1+.75*k, 2.55)+v for v in hexv(.3)], color=GOLD, stroke_width=2, fill_color=CL[k], fill_opacity=.35)
        minis = VGroup(*[hx(k) for k in range(6)]); tsurf = T("six copies glue to one closed flat surface (genus 4)", 26).next_to(minis, RIGHT, .4)
        tP = Table(a=1.7, r=0, c=pt(-4.7, -.7)); tD = Table(a=1.7, r=0, c=pt(-.9, -.7))
        oP = tP.path(even(trace(-0.3, Y0, math.atan2(S3/2, 2.5), 12, 0.0)), color=TEAL, w=3); oD = tD.path(even(trace(-0.3, Y0, 1.0, 150, 0.0)), w=1.5)
        capP = T("a lattice direction: every orbit is periodic", 22, TEAL, w=3.2).next_to(tP, DOWN, .25); capD = T("any other direction: dense, equal time in equal areas", 22, BLUE_, w=3.2).next_to(tD, DOWN, .25)
        cardV = card("Veech's theorem", "For this hexagon every direction is of one of two kinds: all orbits periodic, or every infinite orbit dense and equidistributed.", w=3.9, hs=28, bs=25).move_to(pt(4.2, -.3))
        note = T("almost every orbit is aperiodic, even without a disc", 24, GOLD, w=4.2).next_to(cardV, DOWN, .4)
        self.beat("For this hexagon a theorem of Veech says that every direction is of one of two kinds. | "
                  "In the directions of the triangular lattice every orbit closes, unless it runs into a corner. There are only countably many of them. | "
                  "In every other direction an orbit that misses the corners never closes: it comes close to every point, and spends equal time in equal areas. "
                  "So even without a disc, almost every orbit never repeats.",
                  [cardV, minis, tsurf], par(6, fin(tP), fin(capP), Create(oP, run_time=6, rate_func=linear)), par(14, fin(tD), fin(capD), FadeIn(note, run_time=14, rate_func=squish_rate_func(smooth, .85, 1)), Create(oD, run_time=14, rate_func=linear)))
        self.wipe()
        # aperiodic is not random
        tb0 = Table(a=2.4, r=0, c=pt(-3.9, -.6)); A = trace(-0.3, Y0, 1.0, 60, 0.0); Bq = trace(-0.3, Y0, 1.001, 60, 0.0); s = ValueTracker(0)
        ra = grow(tb0, A, s, color=BLUE_, w=2.2); rb = grow(tb0, Bq, s, color=CORAL, w=2.2)
        ts = [.1*i for i in range(1, 251)]; ds = sep(A, Bq, ts)
        g = graph(ts, ds, w=4.6, h=2.9, color=TEAL, xl="path length (sides)", yl="distance of the two rays", logy=True, xr=(0, 25), yr=(1e-4, 10)).move_to(pt(3.3, -1.1)); bare(g)
        live = always_redraw(lambda: curve(g, ts[:max(2, int(s.get_value()*10))], ds[:max(2, int(s.get_value()*10))], TEAL))
        ttl = T(r"\textbf{aperiodic is not random}", 34, GOLD).move_to(pt(3.3, 2.75)); st = T(r"same start, directions $10^{-3}$ radian apart", 24, MUTED).next_to(ttl, DOWN, .25)
        lam = col(T(r"Lyapunov exponent $=0$", 28, CORAL), T(r"the program finds $2\times10^{-6}$: linear growth over a finite time", 22, MUTED), buff=.15, edge=ORIGIN).next_to(st, DOWN, .28)
        self.play(FadeIn(tb0), run_time=.5); self.add(ra, rb)
        self.beat("But never repeating is not the same as random. | Send two rays from the same point, with directions one thousandth of a radian apart. They stay side by side: "
                  "the gap grows only in proportion to the distance travelled. | "
                  "On a logarithmic scale that curve flattens. The rate of exponential separation, the Lyapunov exponent, is zero. | "
                  "The orbit never repeats, and yet it is perfectly orderly.",
                  [ttl, st, g, fin(live, .1)], RT(10, s.animate(rate_func=linear).set_value(25)), [lam], None)
        self.still(ra, rb, live)

    # ------------------------------------------------------------------ Sinai's disc
    def sinai(self):
        self.sec("Sinai's disc")
        tb = Table(a=2.6, r=0.4, c=pt(-3.6, -.5)); fan = VGroup(); flat = VGroup()
        for i in range(7):
            o = (i-3)*.045; fan.add(tb.path(even(trace(-0.8, 0.17+o, 0.0, 2, 0.4)), color=CORAL, w=2.2))
            q = trace(0.45+o*math.sin(1.0), 0.55+o*math.cos(1.0), -1.0, 2, 0.4); flat.add(tb.path(even(upto(q, cum(q)[1][1]+.42)), color=TEAL, w=2.2))
        nm = T(r"\textbf{Sinai, 1970}", 34, GOLD); p1 = pill("flat wall: parallel rays stay parallel", TEAL, 24); p2 = pill("disc: parallel rays leave as a fan", CORAL, 24); col(nm, p1, p2, buff=.5).move_to(pt(3.5, .2))
        self.beat("Now put the disc back. In nineteen seventy, Sinai proved that obstacles which bulge into the table make the motion chaotic. | "
                  "A flat wall sends parallel rays back as parallel rays. | The disc is a curved mirror, like the back of a spoon: parallel rays leave it as a fan.",
                  [tb, nm], par(3.5, fin(p1), *[Create(x, run_time=3.5, rate_func=linear) for x in flat]), par(4.5, fin(p2), *[Create(x, run_time=4.5, rate_func=linear) for x in fan]))
        self.wipe()
        # the tangent rule
        C = pt(-3.9, -4.3); R = 2.9; disc = Circle(R, color=GOLD, stroke_width=4, fill_color=BG, fill_opacity=1).move_to(C); d = pt(math.cos(-1.0), math.sin(-1.0)); nn = pt(-d[1], d[0]); rays = VGroup(); ends = []; hits = []; outs = []
        for o, cc in ((-.22, BLUE_), (.22, CORAL)):
            S0 = pt(-5.6, 1.5)+o*nn; b = (S0-C) @ d; t = -b-math.sqrt(b*b-((S0-C) @ (S0-C)-R*R)); H = S0+t*d; nr = (H-C)/R; d2 = d-2*(d @ nr)*nr; E = H+3.4*d2
            rays.add(VMobject(color=cc, stroke_width=4).set_points_as_corners([S0, H, E])); ends.append((S0, E)); hits.append((H, nr)); outs.append(d2)
        ql = Line(ends[0][0], ends[1][0], color=INK, stroke_width=2.5); qt = M("q", size=38).next_to(ql, UL, .08); at_ = M(r"\alpha", size=38).move_to((ends[0][1]+ends[1][1])/2+.15*(outs[0]+outs[1]))
        H, nr = hits[1]; nl = DashedLine(H, H+1.5*nr, color=MUTED, stroke_width=2.5); a0 = math.atan2(nr[1], nr[0]); a1 = math.atan2(outs[1][1], outs[1][0])
        pa = Arc(radius=.8, start_angle=a0, angle=a1-a0, arc_center=H, color=MUTED, stroke_width=3); ph = M(r"\phi", size=34, color=MUTED).move_to(H+1.1*pt(math.cos((a0+a1)/2), math.sin((a0+a1)/2)))
        dl = T("disc, radius $r$", 24, MUTED).move_to(pt(-3.9, -2.6))
        def rl(h, f): return col(T(h, 24, MUTED), M(f, size=38), buff=.15)
        r1 = rl(r"free flight of length $\tau$", r"q\ \to\ q+\tau\,\alpha"); r2 = rl("flat wall", r"q\to-q,\qquad \alpha\to-\alpha"); r3 = rl(r"disc, hit at angle $\phi$ to the normal", r"q\to-q,\qquad \alpha\to-\Bigl(\alpha+\frac{2q}{r\cos\phi}\Bigr)")
        col(r1, r2, r3, buff=.55).move_to(pt(3.2, .75)); note = T(r"Once $q$ and $\alpha$ have the same sign they keep it: each visit to the disc increases both.", 24, TEAL, w=5.6).move_to(pt(3.2, -2.75))
        self.beat("As a formula: take two neighbouring rays, a small distance q and a small angle alpha apart. | "
                  "A free flight of length tau adds tau times alpha to the distance. | A flat wall only changes the signs. | "
                  "A collision with the disc adds to the angle: twice q, divided by the radius times the cosine of the angle of incidence. | "
                  "Once distance and angle have the same sign they keep it, and every visit to the disc makes both larger.",
                  par(3, fin(disc), fin(dl), fin(ql), fin(qt), FadeIn(at_, run_time=3, rate_func=squish_rate_func(smooth, .7, 1)), *[Create(x, run_time=3, rate_func=linear) for x in rays]), [r1], [r2], [r3, Create(nl), Create(pa), ph], [note])
        self.wipe()
        # two rays in the table of the paper
        tb76 = Table(a=2.4, r=0.76, c=pt(-3.9, -.6)); ts = [.05*i for i in range(1, 161)]
        starts = [(0.0, Y0, 0.6), (0.3, Y0, 0.5), (X0, Y0, 1.2), (0.86, 0.0, 1.9), (0.9, 0.1, 2.0), (X0, Y0, 0.9), (0.1, Y0, 2.2), (0.4, Y0, 2.6)]
        prs = [(trace(x, y, t, 90, 0.76), trace(x, y, t+1e-3, 90, 0.76)) for x, y, t in starts]; dd = [sep(a_, b_, ts) for a_, b_ in prs]; A, Bq = prs[0]; s = ValueTracker(0)
        ra = grow(tb76, A, s, color=BLUE_, w=2.2); rb = grow(tb76, Bq, s, color=CORAL, w=2.2); ha = head(tb76, A, s, BLUE_, .06); hb = head(tb76, Bq, s, CORAL, .06)
        g = graph(ts, dd[0], w=4.6, h=2.9, color=CORAL, xl="path length (sides)", yl="distance of the two rays", logy=True, xr=(0, 8), yr=(1e-4, 10), nx=4).move_to(pt(3.3, -1.1)); bare(g)
        e0 = sep(trace(-0.3, Y0, 1.0, 30, 0.0), trace(-0.3, Y0, 1.001, 30, 0.0), ts); ce = curve(g, ts, e0, TEAL); le = T("empty hexagon", 20, TEAL).next_to(g.ax.c2p(8, math.log10(e0[-1])), UL, .1)
        live = always_redraw(lambda: curve(g, ts[:max(2, int(s.get_value()*20))], dd[0][:max(2, int(s.get_value()*20))], CORAL, sw=4))
        thin = VGroup(*[curve(g, ts, x, CORAL, sw=1.3).set_stroke(opacity=.55) for x in dd[1:]])
        gd = DashedLine(g.ax.c2p(.3, -3), g.ax.c2p(.3+math.log(1000)/2.395, 0), color=INK, stroke_width=2.5)
        lg = col(T("thick: the pair on the left", 24, CORAL), T("thin: seven other pairs", 24, CORAL), T(r"dashed: $e^{2.395\,s}$, the average rate of the paper", 24, INK), buff=.18).move_to(pt(3.3, 2.4))
        self.play(FadeIn(tb76), run_time=.5); self.add(ra, rb, ha, hb)
        self.beat("Again two rays, one thousandth of a radian apart, now in the table with the disc. | "
                  "For a short while they travel as one line. Then, after a few visits to the disc, they part, and soon they are in different places of the table. | "
                  "On the logarithmic scale the distance climbs roughly along a straight line: exponential growth. Other pairs, the thin curves, are a little faster or slower; "
                  "the dashed line is the average rate of the paper.",
                  [g, ce, le, fin(live, .1)], RT(12, s.animate(rate_func=linear).set_value(6)), [thin, Create(gd), lg])
        self.still(ra, rb, ha, hb, live)

    # ------------------------------------------------------------------ Lyapunov exponent and entropy
    def lyap(self):
        self.sec("The Lyapunov exponent")
        d = dat("billiards_lyap.dat"); g = graph(d["r"], d["len"], w=4.8, h=3.6, color=BLUE_, xl="radius of the disc $r$ (side 1)", yl="Lyapunov exponent", xr=(0, 1), yr=(0, 4), ny=4).move_to(pt(-3.2, -.5))
        c1 = bare(g); d1 = curve(g, d["r"], d["len"], BLUE_, dots=True); c2 = curve(g, d["r"], d["col"], GOLD); d2 = curve(g, d["r"], d["col"], GOLD, dots=True)
        v4 = DashedLine(g.ax.c2p(.4, 0), g.ax.c2p(.4, 4), color=MUTED, stroke_width=1.5); v7 = DashedLine(g.ax.c2p(.76, 0), g.ax.c2p(.76, 4), color=MUTED, stroke_width=1.5)
        t4 = T("poster", 20, MUTED).next_to(v4, UP, .08); t7 = T("paper", 20, MUTED).next_to(v7, UP, .08)
        k1 = T("per unit length", 22, BLUE_).move_to(g.ax.c2p(.19, 3.5)); k2 = T("per collision", 22, GOLD).move_to(g.ax.c2p(.19, 3.0))
        rows = [["$r$", "per length", "per collision", "bits per collision"], ["0.10", "0.428", "0.521", "0.75"], ["0.40", "1.062", "0.821", "1.18"], ["0.60", "1.553", "0.733", "1.06"],
                ["0.76", "2.395", "0.547", "0.79"], ["0.84", "3.568", "0.379", "0.55"]]
        tab = grid(rows, size=24).move_to(pt(3.7, 1.55)); cell = lambda i, j: tab[4*i+j+(1 if i else 0)]
        h4 = SurroundingRectangle(VGroup(*[cell(2, j) for j in range(4)]), color=MUTED, buff=.09, stroke_width=2); h7 = SurroundingRectangle(VGroup(*[cell(4, j) for j in range(4)]), color=GOLD, buff=.09, stroke_width=2.5)
        self.beat("This rate is the Lyapunov exponent. The paper measures it for discs of many sizes. | "
                  "Per unit of length it rises with the radius, because collisions become more frequent: one point zero six for a radius of zero point four, "
                  "and two point four for zero point seven six. | "
                  "Per collision it is different: largest near zero point four, with zero point eight two, and only zero point five five at zero point seven six.",
                  [g, v4, v7, t4, t7, tab], par(3, Create(c1, run_time=3, rate_func=linear), fin(d1), fin(k1), fin(h4), fin(h7)), par(3, Create(c2, run_time=3, rate_func=linear), fin(d2), fin(k2)))
        nx_ = pill(r"why $r=0.76\,a$, then? Part 3", GOLD, 24).move_to(pt(3.7, -.75))
        pos = card("For every $r>0$", "the exponent is positive for almost every orbit: an orbit that left the disc alone would be an orbit of the empty hexagon, and almost all of those are dense.", w=5.3, color=TEAL, hs=26, bs=23).move_to(pt(3.7, -2.5))
        self.beat("So the large disc was not chosen for the largest exponent; the next part gives the reason. | "
                  "For every radius above zero the exponent is positive for almost every orbit. An orbit cannot stay away from the disc: "
                  "it would be an orbit of the empty hexagon, and almost all of those are dense.",
                  [nx_], [pos])
        pes = card("Pesin's formula", r"exponent $=$ entropy: at most $\lambda/\ln 2$ bits per unit of length about the start", w=5.3, color=VIO, hs=26, bs=24).move_to(pt(3.7, -1.6))
        hb = VGroup(SurroundingRectangle(cell(2, 3), color=VIO, buff=.07, stroke_width=3), SurroundingRectangle(cell(4, 3), color=VIO, buff=.07, stroke_width=3))
        rate = T("a rate, not yet a secret: Part 4", 26, CORAL).move_to(pt(3.7, -3.2))
        self.beat("By the formula of Pesin, the exponent is also the entropy of the billiard. | "
                  "Divided by the natural logarithm of two, it is the number of bits per unit of length that the orbit can at most reveal about its start. | "
                  "For our table that is zero point seven nine bits per collision; for the table of the poster, one point one eight. | "
                  "Read the other way round: to follow the orbit, an observer needs that many new bits at every collision. It is a rate, not yet a secret. Part four returns to this.",
                  [FadeOut(VGroup(nx_, pos)), FadeOut(h4), FadeOut(h7)], [pes], [Create(hb)], [rate])

    # ------------------------------------------------------------------ ergodicity: what is proved and what is not
    def ergo(self):
        self.sec("Is it ergodic?")
        cs = pt(-5.05, .75); sc = 1.9; star = Polygon(*[cs+sc*pt(x, y) for x, y in star_pts()], color=GOLD, stroke_width=4, fill_color="#16233D", fill_opacity=1)
        os_ = VMobject(color=BLUE_, stroke_width=2).set_points_as_corners([cs+sc*pt(x, y) for x, y in even(trace_star(0.1, 0.05, 0.4, 40), .02)])
        capS = col(T("every wall curves inwards", 22), pill("theorem (Sinai, 1970)", TEAL, 22), buff=.18, edge=ORIGIN).next_to(star, DOWN, .3)
        tb = Table(a=1.45, r=0.76, c=pt(-1.2, .75)); oh = tb.path(even(trace(X0, Y0, 1.2, 60, 0.76)), w=2)
        capH = col(T("six flat sides and a disc", 22), pill("conjecture, with an argument", CORAL, 22), buff=.18, edge=ORIGIN).next_to(tb, DOWN, .3)
        cj = card("Conjecture", r"For $\tfrac34\,a<r<\tfrac{\sqrt3}{2}\,a$ the billiard map of the hexagon with disc is ergodic.", w=4.4, color=CORAL, hs=28, bs=26).move_to(pt(4.1, 1.85))
        arg = T(r"Supporting argument: the local theorem of Chernov and Sim\'anyi, with the theorem of Part 3. One step is open.", 23, MUTED, w=4.8).next_to(cj, DOWN, .35)
        self.beat("One question is open: is the hexagon with the disc really ergodic? | The theorem of Sinai covers tables in which every wall curves inwards. | "
                  "Ours has six flat sides, and for such tables ergodicity is not known in general. | "
                  "The paper states it as a conjecture, for discs larger than three quarters of the side that do not touch the walls, | "
                  "with a supporting argument built on a local theorem of Chernov and Simanyi and on the theorem of the next part. One step of it is open.",
                  None, par(5, fin(star), fin(capS), Create(os_, run_time=5, rate_func=linear)), par(5, fin(tb), fin(capH), Create(oh, run_time=5, rate_func=linear)), [cj], [arg])
        q1 = pill("simulations agree; that is no proof", MUTED, 22); q2 = pill("ergodic does not say how fast", BLUE_, 22); q3 = pill("the device key does not depend on it", TEAL, 22); col(q1, q2, q3, buff=.22).move_to(pt(4.1, -2.5))
        self.beat("The simulations are consistent with the conjecture, but a simulation is not a proof. | "
                  "And ergodicity only says that time averages equal averages over the square, not how fast. | The device key does not depend on any of this.",
                  [q1], [q2], [q3])
