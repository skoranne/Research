"""Part 4: random numbers from a billiard, what holds and what does not.
Numbers: facts.md part 4 and LaTeX/billiards_pic.tex ("What a computer does to the orbit", "Exponent and uniformity", "Statistical tests",
"Finite precision and prediction").  Pictures that are not figures of the paper are made with the paper's ray code by data/p04_make.jl
(p04_cycle, p04_pi, p04_flip, p04_hist) and are labelled as examples on screen; data/p04_tab_nist.tex is a copy of LaTeX/billiards_tab_nist.tex."""
from common import *


# ---------------- helpers of this part ----------------
def ray(x, y, th, n, r=0.76, a=1.0):
    """trace() of common.py with the direction and the disc normal kept at length one.  trace() takes the disc normal as P/(r a) and never
    renormalises, so an error of the length grows at every visit to the disc (disc hits off the disc by 1e-3 after about 500 collisions at
    r = 0.76 and after about 60 at r = 0.4).  Same arguments and result: [(x, y, kind)], kind 's' start, 'w' wall, 'd' disc."""
    V = hexv(a); P = np.array([x, y], float); d = np.array([math.cos(th), math.sin(th)]); out = [(P[0], P[1], "s")]; W = []
    for k in range(6):
        A = V[k][:2]; e = V[(k+1) % 6][:2]-A; nrm = np.array([e[1], -e[0]]); W.append((A, nrm/np.linalg.norm(nrm)))
    for _ in range(n):
        best = (1e9, None, "w")
        if r > 0:
            b = P @ d; q = b*b-(P @ P-(r*a)**2)
            if q > 0 and -b-math.sqrt(q) > 1e-9: best = (-b-math.sqrt(q), None, "d")
        for A, nrm in W:
            den = d @ nrm
            if den > 1e-12:
                t = ((A-P) @ nrm)/den
                if 1e-9 < t < best[0]: best = (t, nrm, "w")
        t, nrm, kind = best; P = P+t*d
        if kind == "d": nrm = P/math.hypot(P[0], P[1]); P = nrm*r*a
        d = d-2*(d @ nrm)*nrm; d = d/math.hypot(d[0], d[1]); out.append((P[0], P[1], kind))
    return out
def quick(m, f=.15):
    """fade in during the first part of a long animation"""
    return FadeIn(m, shift=UP*.12, rate_func=squish_rate_func(smooth, 0, f))
def reveal(tr, marks):
    """marks = [(alpha, mobject)]: each mobject becomes visible when the tracker passes alpha (Create draws every segment in equal time)"""
    for f, m in marks:
        m.set_z_index(3); m.set_opacity(0); m.add_updater(lambda m, f=f: m.set_opacity(1 if tr.get_value() >= f-1e-9 else 0))
def settle(marks):
    for _, m in marks: m.clear_updaters(); m.set_opacity(1)
def bits16(u): z = int(u*65536); return [(z >> (15-j)) & 1 for j in range(16)]
def bitrow(u, s=.27, gap=.3):
    """the first 16 bits of u as squares: filled = 1; bits 1 to 8 coral, bits 9 to 16 teal"""
    g = VGroup()
    for j, b in enumerate(bits16(u)):
        c = CORAL if j < 8 else TEAL
        g.add(Square(s, stroke_color=c, stroke_width=1.2, fill_color=c, fill_opacity=.9 if b else .06).move_to(RIGHT*(j*s+(gap if j >= 8 else 0))))
    return g
def tick(color=TEAL, s=.42): return VMobject(color=color, stroke_width=7).set_points_as_corners([s*np.array(p) for p in ([-.5, 0, 0], [-.15, -.4, 0], [.55, .45, 0])])
def cross(color=CORAL, s=.42): return VGroup(Line(s*.45*UL, s*.45*DR), Line(s*.45*UR, s*.45*DL)).set_stroke(color, 7)
def nist():
    """rows of the paper's table: name -> [(entry, below the limit)] for the first four columns"""
    R = {}
    for l in open(os.path.join(DATA, "p04_tab_nist.tex")):
        c = [x.strip() for x in l.strip().rstrip("\\").split("&")]
        if len(c) >= 5: R[c[0]] = [(x.replace(r"\textbf{", "").replace("}", "").strip(), "textbf" in x) for x in c[1:5]]
    return R
def cloudmap(x, y, n=520, rad=3):
    """points (2x-1, 2y-1) of the square as a raster: for every pixel the index of the first point that covers it, and its colour (inside the circle blue, outside coral)"""
    idx = np.full((n, n), 1 << 30); rgb = np.zeros((n, n, 3), np.uint8); yy, xx = np.mgrid[-rad:rad+1, -rad:rad+1]; m = xx*xx+yy*yy <= rad*rad+1
    cin, cout = np.array([111, 168, 255]), np.array([240, 119, 108])
    for i in range(len(x)-1, -1, -1):
        a, b = 2*x[i]-1, 2*y[i]-1; cx = int(round((a+1)/2*(n-1-2*rad)))+rad; cy = int(round((1-b)/2*(n-1-2*rad)))+rad
        s = (slice(cy-rad, cy+rad+1), slice(cx-rad, cx+rad+1)); idx[s][m] = i; rgb[s][m] = cin if a*a+b*b <= 1 else cout
    return idx, rgb
def cloud(cm, k, side, c):
    idx, rgb = cm; n = idx.shape[0]; im = ImageMobject(np.dstack([rgb, np.where(idx < k, 255, 0).astype(np.uint8)]))
    im.set_resampling_algorithm(RESAMPLING_ALGORITHMS["bilinear"]); im.height = side*n/(n-7); return im.move_to(c)


class S04(Talk):
    num, title, sub = 4, "Random numbers from a billiard", "what holds, and what does not"
    def construct(self):
        self.opening("This film began with a promise: non-repeating pseudo-random numbers from a billiard. This part asks how much of that promise holds. "
                     "The ideal orbit never repeats. A computed orbit always does. And the raw output can be predicted.")

        # ------------------------------------------------------------------ 1. bits
        self.sec("Bits from wall positions")
        tb = Table(a=2.3, r=0.76, c=LEFT*4.1+DOWN*.5); pts = ray(0.05, -S3/2+1e-9, 1.0, 28); n = len(pts)-1; o = tb.path(pts)
        W = [i for i in range(1, n) if pts[i][2] == "w"]; U = [u for u, p in birkhoff(pts)]
        x0, x1, yb = 0.4, 6.4, 2.35; bx = lambda u: np.array([x0+(x1-x0)*u, yb, 0.0])
        bar = Line(bx(0), bx(1), color=GOLD, stroke_width=5); tk = VGroup(*[Line(bx(k/6)+DOWN*.1, bx(k/6)+UP*.1, color=GOLD, stroke_width=3) for k in range(7)])
        l0 = T("0", 24, MUTED).next_to(tk[0], DOWN, .12); l1 = T("1", 24, MUTED).next_to(tk[6], DOWN, .12)
        lb = T("position $u$ along the wall, as a fraction of the perimeter", 24, MUTED).next_to(bar, UP, .25)
        z0 = T("$u=0$", 22, MUTED).next_to(tb.p(1, 0), RIGHT, .12)
        wd = [Dot(tb.p(pts[i][0], pts[i][1]), radius=.06, color=CORAL) for i in W]; bd = [Dot(bx(u), radius=.07, color=CORAL) for u in U]
        nl = [T("$u_{%d}=%.4f$" % (i+1, math.floor(u*1e4)/1e4), 24).move_to([3.4, 1.45-.36*i, 0]) for i, u in enumerate(U[:11])]
        tr = ValueTracker(0); mk = [(i/n, m) for i, m in zip(W, wd)]+[(i/n, m) for i, m in zip(W, bd)]+[(i/n, m) for i, m in zip(W, nl)]; reveal(tr, mk); self.add(*[m for _, m in mk])
        self.beat("The generator of the poster is simple. Let the particle bounce, | and at each hit on the wall, write down where it landed: "
                  "the position along the wall, as a fraction of the perimeter, between zero and one.",
                  [tb, z0], [quick(VGroup(bar, tk, l0, l1, lb)), RT(9.5, Create(o, rate_func=linear), tr.animate(rate_func=linear).set_value(1))])
        settle(mk); self.play(FadeOut(VGroup(*nl)), run_time=.4)
        h = 4; u = U[h]; B = bits16(u); ring = Circle(.15, color=GOLD, stroke_width=4).move_to(wd[h]); mkr = Line(bx(u)+DOWN*.28, bx(u)+UP*.28, color=GOLD, stroke_width=5)
        uv = T("$u = %.4f\\ldots$" % (math.floor(u*1e4)/1e4), 30).move_to([3.4, 1.35, 0]); s = .34
        cells = VGroup(*[Square(s, stroke_color=CORAL if j < 8 else TEAL, stroke_width=2).move_to([.53+s/2+j*s+(.3 if j >= 8 else 0), .45, 0]) for j in range(16)])
        dg = [T(str(b), 26).move_to(c) for b, c in zip(B, cells)]
        def part(k): lo = int(u*2**k)/2**k; return Rectangle(width=6/2**k, height=.4, stroke_color=GOLD, stroke_width=2, fill_color=GOLD, fill_opacity=.28).move_to(bx(lo+.5/2**k))
        rc = part(0)
        b1 = Brace(VGroup(*cells[:8]), DOWN, buff=.1, color=CORAL); b2 = Brace(VGroup(*cells[8:]), DOWN, buff=.1, color=TEAL)
        c1 = col(T("bits 1 to 8", 24, CORAL), T("where on the wall", 24), buff=.12, edge=ORIGIN).next_to(b1, DOWN, .12)
        c2 = col(T("bits 9 to 16", 24, TEAL), T("fine detail", 24), buff=.12, edge=ORIGIN).next_to(b2, DOWN, .12)
        self.beat("To get bits, write that fraction in binary. | The first bit says which half of the perimeter the ray hit. | The second, which quarter. | The third, which eighth. | "
                  "So the leading bits say roughly where the ray is: on which side, near which corner. | The later bits measure fine detail, far below the length of a side.",
                  [ring, mkr, uv, cells, rc], [Transform(rc, part(1)), dg[0]], [Transform(rc, part(2)), dg[1]], [Transform(rc, part(3)), dg[2]], [*dg[3:8], b1, c1], [*dg[8:], b2, c2])
        self.play(FadeOut(VGroup(ring, mkr, uv, cells, rc, b1, b2, c1, c2, *dg)), run_time=.5)
        rows = VGroup(*[bitrow(U[i]).move_to([3.4, 1.45-.36*i, 0]) for i in range(11)])
        f1 = SurroundingRectangle(VGroup(*[r[:8] for r in rows]), color=CORAL, buff=.07, stroke_width=3); f2 = SurroundingRectangle(VGroup(*[r[8:] for r in rows]), color=TEAL, buff=.07, stroke_width=3)
        m1 = col(T("bits 1 to 8", 24, CORAL), T("remember the corner", 24, CORAL), buff=.1, edge=ORIGIN).next_to(f1, DOWN, .15)
        m2 = col(T("bits 9 to 16", 24, TEAL), T("mixed", 24, TEAL), buff=.1, edge=ORIGIN).next_to(f2, DOWN, .15)
        self.beat("Now look at many hits in a row, one line of bits for each. | With the large disc, the ray stays near one corner for a few hits: the memory of the corner fades over about five wall hits. "
                  "So the leading bits of neighbouring positions are related. They remember. | The later bits have been stirred at every visit to the disc. They are mixed.",
                  RT(5, LaggedStart(*[AnimationGroup(FadeIn(r, shift=LEFT*.2), Indicate(wd[i], color=GOLD, scale_factor=2.2)) for i, r in enumerate(rows)], lag_ratio=.7)), [f1, m1], [f2, m2])

        # ------------------------------------------------------------------ 2. SP 800-22
        self.sec("The tests of SP 800-22")
        R = nist(); names = ["frequency", "block frequency", "runs", "longest run", "matrix rank", "spectral", "non-overlapping templates", "serial", "linear complexity"]
        xn, xc = -6.3, [-2.2, 0.3, 2.8, 5.3]; ry = lambda i: 1.8-.42*i; fs = 24
        hd = [("$r=0.76\\,a$", "bits 1 to 8"), ("$r=0.76\\,a$", "bits 9 to 16"), ("$r=0.40\\,a$", "bits 9 to 16"), ("Xoshiro256++", "(reference)")]
        H = [VGroup(T(a, 24, GOLD).move_to([x, 2.78, 0]), T(b, 24, GOLD).move_to([x, 2.42, 0])) for (a, b), x in zip(hd, xc)]
        ht = T("Test", 24, GOLD).move_to([xn, 2.42, 0], LEFT); ru = Line([xn, 2.15, 0], [6.4, 2.15, 0], color=MUTED, stroke_width=1.5); rl = Line([xn, -1.83, 0], [6.4, -1.83, 0], color=MUTED, stroke_width=1.5)
        nm = VGroup(*[T(t, fs).move_to([xn, ry(i), 0], LEFT) for i, t in enumerate(names)])
        C = [VGroup(*[T(R[t][j][0].replace("/", "\\,/\\,"), fs, CORAL if R[t][j][1] else INK).move_to([xc[j], ry(i), 0]) for i, t in enumerate(names)]) for j in range(4)]
        ft = T("results below the limit, of 188", fs, MUTED).move_to([xn, -2.2, 0], LEFT)
        F = [T("\\textbf{%s}" % v, 28, c).move_to([x, -2.2, 0]) for v, c, x in zip(("163", "0", "0", "2"), (CORAL, TEAL, TEAL, INK), xc)]
        n1 = T("15 tests of NIST SP 800-22, 188 results; 1000 strings of $10^6$ bits; level 1\\,\\%", 24).move_to(DOWN*3.0)
        n2 = T("entry: strings that passed / number required \\quad (9 of the 15 tests are shown)", 24, MUTED).move_to(DOWN*3.45)
        self.beat("The standard check for such bits is a battery of fifteen statistical tests, published by NIST as S P eight hundred twenty two. | "
                  "The paper runs all fifteen, on one thousand strings of one million bits each, at a level of one percent. | "
                  "Each entry in the table is the number of strings that passed, over the number required.", [ht, ru, rl, RT(2, LaggedStart(*[FadeIn(t, shift=RIGHT*.15) for t in nm], lag_ratio=.2))], n1, n2)
        def column(j): return LaggedStart(*[FadeIn(c, shift=UP*.1) for c in C[j]], lag_ratio=.25)
        z = [C[0][names.index(t)] for t in ("block frequency", "matrix rank", "spectral")]
        self.beat("First, the eight leading bits of each position, for our disc of zero point seven six. | Block frequency: no string passes. Matrix rank: none. Spectral test: none. | "
                  "Of the one hundred and eighty eight results of the battery, one hundred and sixty three fail. Raw positions are not good random bits.",
                  [quick(H[0], .3), RT(3, column(0))], RT(4.5, LaggedStart(*[Indicate(c, color=GOLD, scale_factor=1.5) for c in z], lag_ratio=.9)), [ft, F[0]])
        self.beat("Now throw those eight bits away, and keep bits nine to sixteen. | Every row passes. Not one of the hundred and eighty eight results lies below the limit. | "
                  "The same holds for the smaller disc of the poster, zero point four.", [quick(H[1], .3), RT(3, column(1))], F[1], [quick(H[2], .3), RT(3, column(2)), quick(F[2], .3)])
        ch = T("chance alone: 0.6", 22, MUTED).move_to([xc[3], -2.6, 0]); miss = C[3][names.index("non-overlapping templates")]
        self.beat("The last column is a reference: a standard software generator. It misses two of the hundred and eighty eight. | "
                  "By chance alone, perfect strings would miss zero point six on average. So that is not unusual.",
                  [quick(H[3], .3), RT(3, column(3)), quick(F[3], .3)], [ch, Indicate(miss, color=GOLD, scale_factor=1.4)])
        self.wipe()
        pl = row(pill("bits 1 to 8: 163 results fail", CORAL), pill("bits 9 to 16: none", TEAL), pill("poster's disc: none", TEAL), pill("reference generator: 2", MUTED), buff=.3).move_to(UP*2.45)
        if pl.width > 13: pl.scale_to_fit_width(13)
        cd = box(T("\\textbf{Passing says little about security}", 42, CORAL), CORAL, buff=.3).move_to(UP*.95)
        q1 = T("The reference generator passes too, and it is not meant for cryptography.", 28); q2 = T("NIST will revise SP 800-22 and reject its use for assessing cryptographic generators.", 28)
        q3 = T("The paper uses the tests for one purpose: to find faults.", 28, GOLD); col(q1, q2, q3, buff=.45).move_to(DOWN*1.5)
        self.beat("But be careful with what this table says. Passing says little about security. | The reference generator passes too, and it is not meant for cryptography. | "
                  "NIST itself has announced that it will revise this publication, and reject its use for judging cryptographic generators. | "
                  "The paper uses the tests for one purpose only: to find faults. And they did find one, in the leading bits.", [pl, cd], q1, q2, q3)

        # ------------------------------------------------------------------ 3. uniform is not independent
        self.sec("Evenly spread is not independent")
        d = dat("p04_hist.dat")
        g1 = graph([0, 1], [1, 1], w=4.9, h=2.7, color=GOLD, xl="position $u$", yl="count / mean", xr=(0, 1), yr=(0, 1.2), nx=5, ny=6, sw=1.5).move_to(LEFT*2.9+UP*.1)
        g2 = graph([0, 1], [1, 1], w=4.9, h=2.7, color=GOLD, xl="sine of the angle, $p$", xr=(0, 1), yr=(0, 1.2), nx=4, ny=6, sw=1.5).move_to(RIGHT*3.7+UP*.1)
        for i, v in enumerate(("$-1$", "$-0.5$", "0", "0.5", "1")): g2.lab.submobjects[i] = T(v, 22, MUTED).move_to(g2.lab[i])      # the axis runs from p = -1 to 1
        def bars(g, v, a, b):
            w = (g.ax.c2p(b, 0)[0]-g.ax.c2p(a, 0)[0])/len(v); y0 = g.ax.c2p(a, 0)[1]
            return VGroup(*[Rectangle(width=w*.82, height=max(g.ax.c2p(a, y)[1]-y0, 1e-3), stroke_width=0, fill_color=BLUE_, fill_opacity=.9).move_to([g.ax.c2p(a, 0)[0]+w*(i+.5), y0, 0], DOWN) for i, y in enumerate(v)])
        h1, h2 = bars(g1, d["u"], 0, 1), bars(g2, d["p"], 0, 1)
        t1 = T("100 cells, $p$-value 0.652", 26).next_to(g1.ax, UP, .25); t2 = T("100 cells, $p$-value 0.721", 26).next_to(g2.ax, UP, .25)
        ms = T("evenly spread is not the same as independent", 34, GOLD).move_to(DOWN*3.1)
        hn = T("histograms: $10^6$ wall positions \\quad $p$-values: the paper's test", 20, MUTED).move_to(DOWN*2.4)
        self.beat("Are the positions at least spread evenly along the wall? Yes. | A chi-square test on one hundred cells accepts a uniform position, and a uniform sine of the angle, "
                  "with p values of zero point six five and zero point seven two. | But evenly spread is not the same as independent. The poster's own test shows the difference: an estimate of pi.",
                  [g1[0], g1[2], g2[0], g2[2]], [RT(3, GrowFromEdge(h1, DOWN), GrowFromEdge(h2, DOWN), FadeIn(g1[1]), FadeIn(g2[1])), quick(t1, .3), quick(t2, .3), quick(hn, .3)], ms)
        self.wipe()
        P = dat("p04_pi.dat"); X, Y = np.array(P["x"]), np.array(P["y"]); N = len(X); fr = lambda v: (256*v) % 1; sq = 4.1
        cA, cB = LEFT*3.4+UP*.55, RIGHT*3.4+UP*.55; mA, mB = cloudmap(X, Y), cloudmap(fr(X), fr(Y)); kA, kB = ValueTracker(0), ValueTracker(0)
        def panel(c): return VGroup(Square(sq, color=MUTED, stroke_width=2).move_to(c), Circle(sq/2, color=GOLD, stroke_width=3).move_to(c))
        pA, pB = panel(cA), panel(cB); iA = always_redraw(lambda: cloud(mA, kA.get_value(), sq, cA)); iB = always_redraw(lambda: cloud(mB, kB.get_value(), sq, cB))
        tA = T("two positions, 8 wall hits apart", 26).move_to(cA+DOWN*(sq/2+.35)); tB = T("the same, 8 leading bits dropped", 26).move_to(cB+DOWN*(sq/2+.35))
        rA = M("\\pi\\approx 3.0473", size=44, color=CORAL).move_to(cA+DOWN*(sq/2+.95)); rB = M("\\pi\\approx 3.1416", size=44, color=TEAL).move_to(cB+DOWN*(sq/2+.95))
        sA = T("wrong by 182 standard errors", 24, CORAL).move_to(cA+DOWN*(sq/2+1.5)); sB = T("within 0.1 standard errors", 24, TEAL).move_to(cB+DOWN*(sq/2+1.5))
        nt = T("picture: 3000 points \\quad numbers: $10^7$ points", 22, MUTED).move_to(DOWN*3.6)
        fm = col(M("\\pi\\approx 4\\times\\frac{\\text{points inside the circle}}{\\text{all points}}", size=38), T("a Monte Carlo estimate", 26, MUTED), buff=.4, edge=ORIGIN).move_to(cB)
        self.add(iA)
        self.beat("Throw points into a square, and count how many fall inside the circle. Four times that share should be pi. | "
                  "For the two coordinates of a point, take two wall positions, eight hits apart, with all their bits. | "
                  "With ten million points, the paper finds three point zero four seven. That is wrong by one hundred and eighty two standard errors. | "
                  "The ray remembers its corner, so the second coordinate is not independent of the first.",
                  [pA, fm], [quick(tA, .2), RT(7, kA.animate(rate_func=linear).set_value(N))], [rA, sA], nt)
        iA.clear_updaters(); self.play(FadeOut(fm), run_time=.4); self.add(iB)
        self.beat("Now drop the eight leading bits of every position, and repeat. | Three point one four one six: within a tenth of a standard error. | "
                  "To the eye, the two clouds look the same. The count tells them apart. That is how sensitive the use of such numbers is.",
                  [quick(pB, .15), quick(tB, .15), RT(6, kB.animate(rate_func=linear).set_value(N))], [rB, sB], [Indicate(rA, color=CORAL, scale_factor=1.15), Indicate(rB, color=TEAL, scale_factor=1.15)])
        iB.clear_updaters()

        # ------------------------------------------------------------------ 4. finite precision
        self.sec("A computer always repeats")
        tb = Table(a=2.5, r=0.76, c=LEFT*3.4+DOWN*.3); pts = ray(-0.2, -S3/2+1e-9, 1.2, 70); oa, ob = tb.path(pts[:31], w=2), tb.path(pts[30:], w=2)
        cd = card("The ideal billiard", "Real numbers: almost every orbit is aperiodic. It never returns exactly to a state it has had.", w=4.6, color=TEAL).move_to(RIGHT*3.5+DOWN*.3)
        self.beat("Now to the word non-repeating. For the ideal billiard, with real numbers, it is true. | Almost every orbit is aperiodic: it never comes back exactly to a state it has had.",
                  [tb, RT(5, Create(oa, rate_func=linear))], [quick(cd, .2), RT(6, Create(ob, rate_func=linear))])
        self.wipe()
        G0 = np.array([-5.8, -2.55, 0.0]); cs = .3; cc = lambda i, j: G0+cs*np.array([i+.5, j+.5, 0.0])
        gl = VGroup(*[Line(G0+cs*k*RIGHT, G0+cs*k*RIGHT+cs*16*UP, color=MUTED, stroke_width=1, stroke_opacity=.45) for k in range(17)],
                    *[Line(G0+cs*k*UP, G0+cs*k*UP+cs*16*RIGHT, color=MUTED, stroke_width=1, stroke_opacity=.45) for k in range(17)],
                    Square(cs*16, color=GOLD, stroke_width=3).move_to(G0+cs*8*(UP+RIGHT)))
        ax1 = T("position $u$", 24, MUTED).next_to(gl, DOWN, .2); ax2 = T("sine of the angle, $p$", 24, MUTED).rotate(PI/2).next_to(gl, LEFT, .2)
        e1 = M("2^{b}\\times 2^{b}=2^{2b}\\ \\text{states}", size=46); e2 = T("here $b=4$: \\ $16\\times16=256$ cells", 30); e3 = T("(an example; the paper measures $b=6$ to $18$)", 22, MUTED)
        col(e1, e2, e3, buff=.35).move_to(RIGHT*3.2+UP*1.6)
        self.beat("A computer has no real numbers. Give it b bits for the position, and b bits for the angle. | Then the billiard has only two to the power two b states. | "
                  "Here b is four: two hundred and fifty six cells. After every hit, the state is rounded to its cell.", [gl, ax1, ax2], e1, [e2, e3])
        cy = dat("p04_cycle.dat"); S = [(int(i), int(j)) for i, j in zip(cy["i"], cy["j"])]; k0 = S.index(S[-1]); ns = len(S)-1          # S[ns] == S[k0]: the cell that returns
        fill = [Square(cs*.92, stroke_width=0, fill_color=BLUE_, fill_opacity=.6).move_to(cc(*c)) for c in S[:ns]]; fill[0].set_fill(GOLD, .9)
        def hop(a, b):
            if abs(a[0]-b[0]) > 8:                                             # u is periodic: leave at one edge, enter at the other
                s = 16 if a[0] < b[0] else -16; A, B = cc(*a), cc(*b); A2, B2 = cc(b[0]-s, b[1]), cc(a[0]+s, a[1])
                return VGroup(Line(A, (A+A2)/2), Line((B2+B)/2, B)).set_stroke(BLUE_, 2.5)
            return Line(cc(*a), cc(*b), color=BLUE_, stroke_width=2.5)
        hp = [hop(S[i], S[i+1]) for i in range(ns)]
        fl = [Square(cs, stroke_width=0, fill_color=GOLD, fill_opacity=.95).move_to(cc(*S[k0+i % (ns-k0)])) for i in range(2*(ns-k0))]
        e4 = T("step %d lands on an old cell: a loop of %d cells" % (ns, ns-k0), 28).move_to(RIGHT*3.2+DOWN*.6); e5 = T("\\textbf{Every computed orbit ends in a cycle}", 32, CORAL).move_to(RIGHT*3.2+DOWN*1.5)
        hops = [AnimationGroup(Create(hp[i]), *([FadeIn(fill[i+1])] if i+1 < ns else [])) for i in range(ns)]
        red = [m.animate(rate_func=squish_rate_func(smooth, 0, .15)).set_color(CORAL) for m in fill[k0:]+hp[k0:]]
        self.beat("Follow one rounded orbit. | It hops from cell to cell, and sooner or later it must land on a cell it has already visited. | "
                  "From there it has no choice: the same loop, again and again. | Every computed orbit ends in a cycle.",
                  fill[0], RT(7.5, LaggedStart(*hops, lag_ratio=1)), [*red, quick(e4, .15), RT(5.5, LaggedStart(*[FadeIn(q, rate_func=there_and_back) for q in fl], lag_ratio=.5))], e5)
        self.wipe()
        d = dat("billiards_precision.dat")
        g = graph(d["b"], d["ours"], w=6.0, h=3.7, color=BLUE_, xl="bits per coordinate, $b$", yl="steps before a repeat / $2^b$", xr=(6, 18), yr=(0, 2.5), nx=6, ny=5).move_to(LEFT*2.6+DOWN*.2)
        dsh = DashedLine(g.ax.c2p(6, 1.2533), g.ax.c2p(18, 1.2533), color=GOLD, stroke_width=3); dl = T("random map: 1.25", 22, GOLD).next_to(g.ax.c2p(8, 1.2533), UP, .1)
        do = curve(g, d["b"], d["ours"], BLUE_, dots=True); cp = curve(g, d["b"], d["poster"], MUTED, sw=2); dp = curve(g, d["b"], d["poster"], MUTED, dots=True)
        lo = T("$r=0.76\\,a$", 22, BLUE_).next_to(g.ax.c2p(14, 2.15), UP, .1); lp = T("$r=0.40\\,a$", 22, MUTED).next_to(g.ax.c2p(10, .36), DOWN, .1)
        f1 = M("\\sqrt{\\pi/2}\\;2^{b}\\approx 1.25\\times 2^{b}", size=42); f1s = T("steps before the first repeat, if rounding acts like a random map", 24, MUTED, w=4.6)
        f2 = T("the square root of the number of states", 26, GOLD, w=4.6); f3 = T("measured for $r=0.76\\,a$: 0.64 to 2.15 times $2^b$, for $b=6$ to $18$", 26, w=4.6)
        fc = col(f1, f1s, f2, f3, buff=.4).move_to(RIGHT*4.2+DOWN*.1)
        self.beat("How soon? If rounding acts like a random map, the first repeat comes after about one point two five times two to the power b steps. | "
                  "That is about the square root of the number of states, not the number itself. | "
                  "Measured for our disc: between zero point six four and two point one five times two to the power b, for six to eighteen bits.",
                  [g[0], g[2], dsh, dl, f1, f1s], f2, [RT(3, Create(g[1]), Create(cp), FadeIn(do), FadeIn(dp)), quick(VGroup(lo, lp, f3), .3)])
        self.play(FadeOut(fc), run_time=.4)
        k1 = M("\\approx 2^{52}\\ \\text{steps}", size=50); k1s = T("double precision: an extrapolation", 24, MUTED); k2 = T("long, but not forever", 30, GOLD)
        k3 = T("\\textbf{A long period is not security}", 30, CORAL)
        ct = row(*[box(T("\\texttt{%04d}" % i, 24, MUTED if i < 4 else GOLD), MUTED if i < 4 else GOLD, buff=.12) for i in range(1, 5)], buff=.12); k4 = T("a counter: everyone knows the next number", 22, MUTED)
        col(k1, k1s, k2, k3, ct, k4, buff=.38).move_to(RIGHT*4.2+DOWN*.1)
        self.beat("Continued to double precision, this law gives about two to the power fifty two steps. That is an extrapolation, | "
                  "and a long time, but not forever. And a long period is not security. | A counter has a long period, and everyone knows its next number.",
                  [k1, k1s], [k2, k3], [RT(3, LaggedStart(*[FadeIn(c, shift=UP*.1) for c in ct], lag_ratio=.6)), quick(k4, .3)])

        # ------------------------------------------------------------------ 5. prediction
        self.sec("Two positions give the orbit away")
        tb = Table(a=2.5, r=0.76, c=LEFT*3.7+DOWN*.3); pT = ray(-0.4, -S3/2+1e-9, 2.65, 40); pP = ray(-0.4, -S3/2+1e-9, 2.65+1e-4, 40)          # the observer's first direction is off by 1e-4
        js = next(i for i in range(41) if math.hypot(pT[i][0]-pP[i][0], pT[i][1]-pP[i][1]) > .19 or pT[i][2] != pP[i][2]); nn = js+3; pT, pP = pT[:nn+1], pP[:nn+1]; m = 13
        A, Bp = tb.p(*pT[0][:2]), tb.p(*pT[1][:2]); dA, dB = Dot(A, radius=.1, color=CORAL), Dot(Bp, radius=.1, color=CORAL)
        out = lambda P: P+.32*(P-tb.c)/np.linalg.norm(P-tb.c); la = T("1", 24, CORAL).move_to(out(A)); lbb = T("2", 24, CORAL).move_to(out(Bp)); ab = Line(A, Bp, color=CORAL, stroke_width=4)
        pr = tb.path(pT[1:m+1], color=CORAL, w=2.5); Wp = [i for i in range(2, m+1) if pT[i][2] == "w"]; pd = [Dot(tb.p(pT[i][0], pT[i][1]), radius=.055, color=CORAL) for i in Wp]
        tr = ValueTracker(0); mk = [((i-1)/(m-1), q) for i, q in zip(Wp, pd)]; reveal(tr, mk)
        s1 = pill("two positions in a row", CORAL, 28); s2 = pill("one straight line", GOLD, 28); s3 = pill("every later position", CORAL, 28); col(s1, s2, s3, buff=.9, edge=ORIGIN).move_to(RIGHT*3.4+DOWN*.2)
        a1 = arrow(s1.get_bottom(), s2.get_top()); a2 = arrow(s2.get_bottom(), s3.get_top())
        self.add(*pd)
        self.beat("Prediction is the more serious limit. | Suppose an observer sees two positions in a row. | Two points fix a straight line, and that line is the ray. | "
                  "From here, the observer can compute every later hit.", tb, [dA, dB, la, lbb, s1], [Create(ab), a1, s2], [quick(VGroup(a2, s3), .2), RT(7, Create(pr, rate_func=linear), tr.animate(rate_func=linear).set_value(1))])
        settle(mk); self.play(FadeOut(VGroup(pr, *pd, s1, s2, s3, a1, a2, ab)), run_time=.5)
        oT = tb.path(pT, color=BLUE_, w=6, op=.6); oP = tb.path(pP, color=CORAL, w=2.2); rg = Circle(.26, color=GOLD, stroke_width=5).move_to(tb.p(*pT[js][:2]))
        lg = col(row(Line(ORIGIN, RIGHT*.7, color=BLUE_, stroke_width=6, stroke_opacity=.6), T("the true orbit", 28), buff=.25), row(Line(ORIGIN, RIGHT*.7, color=CORAL, stroke_width=2.5), T("the observer's orbit", 28), buff=.25),
                 T("(an example: the first direction is off by 0.0001 radian)", 22, MUTED, w=5), buff=.4).move_to(RIGHT*3.4+UP*.9)
        lv = T("here the prediction leaves the orbit", 28, GOLD).move_to(RIGHT*3.4+DOWN*1.4)
        self.beat("The only protection is that the observer knows the two positions to limited accuracy. | "
                  "The small error grows at every visit to the disc. So the predicted orbit follows the true one for a number of hits, | and then leaves it.",
                  lg, RT(8, Create(oT, rate_func=linear), Create(oP, rate_func=linear)), [Create(rg), lv])
        self.play(FadeOut(VGroup(lg, lv)), run_time=.4)
        d = dat("billiards_predict.dat")
        g = graph(d["k"], d["ours"], w=5.0, h=3.4, color=BLUE_, xl="bits known of each position, $k$", yl="positions predicted", xr=(0, 48), yr=(0, 35), nx=6, ny=7, dots=True).move_to(RIGHT*3.7+DOWN*.1)
        dp = curve(g, d["k"], d["poster"], MUTED, dots=True); c_ = np.polyfit(d["k"], d["ours"], 1); fit = Line(g.ax.c2p(4, c_[0]*4+c_[1]), g.ax.c2p(48, c_[0]*48+c_[1]), color=GOLD, stroke_width=2.5)
        r24 = Circle(.14, color=GOLD, stroke_width=3).move_to(g.ax.c2p(24, 15)); r48 = Circle(.14, color=GOLD, stroke_width=3).move_to(g.ax.c2p(48, 31))
        t24 = T("15", 26, GOLD).next_to(r24, UL, .05); t48 = T("31", 26, GOLD).next_to(r48, LEFT, .12)
        lo = T("$r=0.76\\,a$", 22, BLUE_).move_to(g.ax.c2p(3, 32), LEFT); lp = T("$r=0.40\\,a$", 22, MUTED).move_to(g.ax.c2p(3, 28), LEFT)
        sl = T("0.70 positions per bit", 26, GOLD).move_to(g.ax.c2p(33, 5))
        self.beat("How many hits? Give the observer the two positions to k bits each. | With twenty four bits, the next fifteen positions are predicted to one thirty-second of the perimeter, in the median case. | "
                  "With forty eight bits, thirty one. | A straight line: zero point seven zero positions for every bit known.",
                  [g[0], g[2], lo, lp, RT(2.5, LaggedStart(*[FadeIn(q) for q in g[1]], lag_ratio=.3), LaggedStart(*[FadeIn(q) for q in dp], lag_ratio=.3))], [r24, t24], [r48, t48], [Create(fit), sl])
        self.play(FadeOut(VGroup(tb, oT, oP, rg, dA, dB, la, lbb)), run_time=.5)
        q1 = M("\\frac{\\ln 2}{\\text{exponent per wall hit}}=0.71", size=40); q1s = T("measured slope: 0.70 positions per bit", 26, GOLD)
        q2 = T("The exponent does not hide the start. It is the rate at which an observer must be given new bits.", 28, w=5.6)
        q3 = box(T("Raw billiard output is not cryptographically secure, whatever its period.", 28, CORAL, w=5.3), CORAL)
        col(q1, q1s, q2, q3, buff=.42).move_to(LEFT*3.5+DOWN*.15)
        self.beat("That slope is the Lyapunov exponent in another form: the logarithm of two, divided by the exponent per wall hit, is zero point seven one. | "
                  "So the exponent does not hide the start. It is the rate at which the observer must be handed new bits. | "
                  "Raw billiard output is therefore not cryptographically secure, whatever its period.", [q1, q1s], q2, q3)

        # ------------------------------------------------------------------ 6. sensitivity
        self.sec("Sensitivity to the start")
        w = .11; st = VGroup(*[Square(.095, stroke_color=BLUE_ if i < 52 else VIO, stroke_width=1.2, fill_color=BLUE_ if i < 52 else VIO, fill_opacity=.25).move_to([(i-51.5)*w, 2.5, 0]) for i in range(104)])
        fp = Square(.095, stroke_color=CORAL, stroke_width=1.5, fill_color=CORAL, fill_opacity=1).move_to(st[103])
        sx = T("the start: 104 bits", 24).move_to(UP*2.95); su = T("52 bits of the position", 20, BLUE_).move_to([-26*w, 2.2, 0]); sp = T("52 bits of the angle", 20, VIO).move_to([26*w, 2.2, 0])
        sf = T("flip one", 20, CORAL).next_to(fp, DOWN, .2).align_to(fp, RIGHT)
        d = dat("p04_flip.dat"); ne = next(i for i, v in enumerate(d["diff"]) if v > 0)
        g = graph([0, 64], [4, 4], w=6.6, h=2.9, color=MUTED, xl="wall position (one example)", yl="output bits that differ, of 8", xr=(0, 64), yr=(0, 8), nx=8, ny=4, sw=1.5).move_to(LEFT*2.2+DOWN*.75)
        w1 = g.ax.c2p(1, 0)[0]-g.ax.c2p(0, 0)[0]; y0 = g.ax.c2p(0, 0)[1]
        bs = VGroup(*[Rectangle(width=w1*.75, height=g.ax.c2p(0, v)[1]-y0, stroke_width=0, fill_color=CORAL, fill_opacity=.95).move_to([g.ax.c2p(k, 0)[0], y0, 0], DOWN) for k, v in zip(d["n"], d["diff"]) if v > 0])
        hf = T("half", 20, MUTED).next_to(g.ax.c2p(64, 4), RIGHT, .1)
        yq = g.ax.c2p(0, 1.1)[1]; br = VGroup(Line([g.ax.c2p(.5, 0)[0], yq, 0], [g.ax.c2p(ne+.5, 0)[0], yq, 0]), Line([g.ax.c2p(.5, 0)[0], yq-.1, 0], [g.ax.c2p(.5, 0)[0], yq+.1, 0]),
                                              Line([g.ax.c2p(ne+.5, 0)[0], yq-.1, 0], [g.ax.c2p(ne+.5, 0)[0], yq+.1, 0])).set_stroke(TEAL, 3)
        bl = T("equal: %d positions" % ne, 22, TEAL).next_to(br, UP, .12).align_to(br, LEFT).shift(RIGHT*.15)
        v1 = M("0.4999", size=64, color=TEAL); v2 = T("of $10^6$ output bits change, on average", 24, w=3.5); v3 = T("0.4981 to 0.5017 over 832 flips; ideal: 0.5", 22, MUTED, w=3.5)
        v4 = T("equal for up to 34 positions at the start: discard them", 26, GOLD, w=3.5); col(v1, v2, v3, v4, buff=.32).move_to(RIGHT*4.6+DOWN*.75)
        self.beat("One thing the billiard does well. Change the start by a single bit, and the output should change completely. | "
                  "The paper flips each of the one hundred and four bits of the start. On average, zero point four nine nine nine of a million output bits change. One half is ideal. | "
                  "But the two outputs can agree for up to thirty four positions at the beginning, and those must be thrown away.",
                  [st, sx, su, sp, fp, sf], [g[0], g[1], g[2], hf, RT(3, LaggedStart(*[GrowFromEdge(b, DOWN) for b in bs], lag_ratio=.15)), quick(VGroup(v1, v2, v3), .3)], [br, bl, v4])

        # ------------------------------------------------------------------ 7. conclusion
        self.sec("The honest answer")
        qq = T("Non-repeating pseudo-random numbers from a billiard?", 38, GOLD).move_to(UP*2.3)
        r1 = row(tick(), T("The ideal orbit never repeats.", 36), buff=.45); r2 = row(cross(), T("A computed orbit always repeats: after about $1.25\\times2^{b}$ steps.", 36), buff=.45)
        r3 = row(cross(), T("Raw output can be predicted from two positions.", 36), buff=.45); col(r1, r2, r3, buff=.75).move_to(DOWN*.6)
        self.beat("So: non-repeating pseudo-random numbers from a billiard? | The ideal orbit never repeats. That part is true. | A computed orbit always repeats. | "
                  "And the raw output can be predicted from two positions.", qq, r1, r2, r3)
        self.wipe()
        tb = Table(a=1.55, r=0.76, c=LEFT*4.5+UP*.5); o = tb.path(ray(-0.2, -S3/2+1e-9, 1.2, 44), w=2)
        tl = col(T("a good mixer", 30, TEAL), T("a poor keeper of secrets", 30, CORAL), buff=.2, edge=ORIGIN).next_to(tb, DOWN, .4)
        c1 = card("The secret", "in the walls of a real cavity, which differ from chip to chip: the device key", w=5.0, color=GOLD).move_to(RIGHT*3.3+UP*1.55)
        c2 = card("The randomness", "from the quantum noise of light at the detectors, not from the orbit: the entropy source", w=5.0, color=TEAL).move_to(RIGHT*3.3+DOWN*.95)
        a1 = arrow(tb.get_right()+RIGHT*.15, c1.get_left(), GOLD); a2 = arrow(tb.get_right()+RIGHT*.15, c2.get_left(), TEAL)
        self.beat("The billiard is a good mixer, and a poor keeper of secrets. | So the paper uses it in another way. The secret goes into the walls of a real cavity, which differ from chip to chip. That is the device key. | "
                  "And the randomness comes from the quantum noise of light at the detectors, not from the orbit.", [tb, quick(tl, .3), RT(5, Create(o, rate_func=linear))], [a1, c1], [a2, c2])
        nx = pill("in the chip, light lives for about 8 reflections", MUTED, 26).move_to(DOWN*3.1)
        self.beat("In the chip there is not even a long orbit to use: light lasts for about eight reflections. How rays become light is the next part.", nx)

        self.closing("Leading bits remember the corner. Bits nine to sixteen pass every test, and passing says little about security. | "
                     "With b bits per coordinate, a computed orbit repeats after about one point two five times two to the power b steps. | "
                     "Two positions give the orbit away: zero point seven positions for every bit known. | "
                     "A good mixer, a poor keeper of secrets. So the secret goes into the walls, and the randomness comes from quantum noise.",
                     "Leading bits remember the corner. Bits 9 to 16 pass the tests of SP 800-22, and passing says little about security.",
                     "With $b$ bits per coordinate, a computed orbit repeats after about $1.25\\times2^{b}$ steps.",
                     "Two positions fix the orbit: 0.70 positions predicted for every bit known.",
                     "A good mixer, a poor keeper of secrets: the secret goes into the walls, the randomness comes from quantum noise.")
