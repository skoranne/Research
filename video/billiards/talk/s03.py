"""Part 3: the three-quarter theorem (Theorem 1 of LaTeX/billiards_pic.tex) and the choice of the disc.
Numbers: facts.md part 3, the paper, julia/MetaFD/results/billiard/{horizon,memory}.txt."""
from common import *
RHO = S3/2                                                    # inradius of the hexagon of side 1

# ---------------- helpers of this part ----------------
def U(deg): a = math.radians(deg); return np.array([math.cos(a), math.sin(a), 0.0])
def xy(name): d = dat(name); return list(zip(d["x"], d["y"]))
def hitw(P, d):
    """next wall point of the empty hexagon (side 1) from P along d"""
    q = trace(P[0], P[1], math.atan2(d[1], d[0]), 1, 0)[1]; return np.array([q[0], q[1]])
def foot(P, d):
    """foot of the perpendicular from the centre on the line through P along the unit vector d"""
    P = np.array(P[:2], float); d = np.array(d[:2], float); return P-(P @ d)*d
def cdist(pts):
    """smallest distance from the centre to the chords of an orbit"""
    m = 9.0
    for A, B in zip(pts[:-1], pts[1:]):
        A = np.array(A[:2], float); e = np.array(B[:2], float)-A; t = min(1.0, max(0.0, -(A @ e)/(e @ e))); m = min(m, float(np.linalg.norm(A+t*e)))
    return m
def ptrace(V, P, d, n):
    """orbit in a convex polygon with corners V (counter-clockwise) from P along d: n collisions, same rule as trace()"""
    P = np.array(P, float); d = np.array(d, float); d /= np.linalg.norm(d); out = [P.copy()]
    for _ in range(n):
        best = (1e9, None)
        for k in range(len(V)):
            A = np.array(V[k], float); e = np.array(V[(k+1) % len(V)], float)-A; nrm = np.array([e[1], -e[0]]); nrm /= np.linalg.norm(nrm)
            den = d @ nrm
            if den > 1e-12:
                t = ((A-P) @ nrm)/den
                if 1e-9 < t < best[0]: best = (t, nrm)
        t, nrm = best; P = P+t*d; d = d-2*(d @ nrm)*nrm; out.append(P.copy())
    return out
def wallcut(pts, nw):
    """an orbit from trace() cut after nw wall collisions"""
    k = 0
    for i, p in enumerate(pts):
        k += p[2] == "w"
        if k == nw: return pts[:i+1]
    return pts
def tip(A, B, color=BLUE_, s=.17, at=.55):
    A = np.array(A, float); B = np.array(B, float); d = (B-A)/np.linalg.norm(B-A); n = np.array([-d[1], d[0], 0.0]); c = A+at*(B-A)
    return Polygon(c+s*d, c-.6*s*d+.55*s*n, c-.6*s*d-.55*s*n, color=color, fill_color=color, fill_opacity=1, stroke_width=0)
def chord(A, B, color=BLUE_, w=4, at=.55): return VGroup(Line(A, B, color=color, stroke_width=w), tip(A, B, color, at=at))
def ang(c, a0, a1, rad=.5, color=BLUE_, w=3): return Arc(radius=rad, start_angle=math.radians(a0), angle=math.radians(a1-a0), arc_center=c, color=color, stroke_width=w)
def dash(m, n=30): return DashedVMobject(m, num_dashes=n)
def corner(F, u, v, s=.15): return VMobject(color=MUTED, stroke_width=2).set_points_as_corners([F+s*u, F+s*u+s*v, F+s*v])
class Follow(Animation):
    """a dot that rides on the tip of a path while Create draws it"""
    def __init__(s, dot, path, **k): s.path = path; super().__init__(dot, introducer=True, remover=True, rate_func=linear, **k)
    def interpolate_mobject(s, alpha):
        if s.path.has_points(): s.mobject.move_to(s.path.get_end())
def ray(path, color=INK, rad=.07):
    """animations that draw a path at constant speed with a ball at its tip"""
    return [Create(path, rate_func=linear), Follow(Dot(radius=rad, color=color), path)]
def gparts(g):
    """(axes, curve, labels) of a graph() from common.py, whatever copies of the axes it holds before the curve"""
    return VGroup(*g.submobjects[:-2]), g.submobjects[-2], g.submobjects[-1]
def rlabel(R, size=34):
    """'r = 0.40 a' that follows the tracker R"""
    g = VGroup(M("r=", size=size), DecimalNumber(R.get_value(), num_decimal_places=2, font_size=size, color=INK), M("a", size=size)).arrange(RIGHT, buff=.1, aligned_edge=DOWN)
    g[1].add_updater(lambda m: m.set_value(R.get_value())); return g


class S03(Talk):
    num, title, sub = 3, "The three-quarter theorem", "when every orbit meets the disc, and the choice of the radius"
    def construct(self):
        self.opening("Part two put a disc into the hexagon. But does every ray meet it? This part proves the one theorem of the film: yes, exactly when the radius exceeds three quarters of the side. Then it shows what a large disc costs, and why the chip has six feeds.")
        self.free(); self.grow(); self.half1(); self.half2(); self.others(); self.runs(); self.memory(); self.price(); self.choice(); self.feeds()
        self.closing("Four things to remember. A free orbit exists exactly when the radius is at most three quarters of the side. | "
                     "Square and triangle cannot be closed by a disc. The hexagon can. | "
                     "At zero point seven six, no run exceeds three, and the angle is forgotten after about sixteen wall collisions. | "
                     "But a large disc remembers the corner: so stay just above three quarters, and feed all six corners. Next: the billiard as a generator of random numbers.",
                     r"A free orbit exists if and only if $r\le\tfrac34a$; the last one is the midpoint hexagon.",
                     r"Square and triangle cannot be closed by a centred disc; the hexagon can.",
                     r"$r=0.76\,a$: no run above 3; the angle is forgotten after about 16 wall collisions.",
                     r"A large disc remembers the corner: stay just above $\tfrac34a$, and feed all six corners.")

    # ---------------------------------------------------------------- free orbits
    def free(self):
        self.sec("Orbits that miss the disc")
        tb = Table(a=2.5, r=0.4, c=LEFT*3.5+DOWN*.3); lab = M(r"r=0.4\,a", size=32, color=MUTED).next_to(tb, DOWN, .25)
        op = tb.path(xy("billiards_orbit_poster.dat"), w=2.2); F = xy("billiards_orbit_free.dat"); of = tb.path(F[:14], color=CORAL, w=4)
        self.beat("In the table of the 2018 poster, the disc has a radius of zero point four of the side. | "
                  "A typical orbit hits the disc again and again, and each hit spreads the rays.", [tb, lab], RT(9, ray(op)))
        self.beat("But the same table holds orbits of another kind. | "
                  "This one runs around the disc and never touches it.",
                  op.animate.set_stroke(opacity=.18), RT(8, ray(of)))
        c1 = card("Free orbit", "never touches the disc: it moves as in the empty hexagon and adds no chaos", w=5.2, color=CORAL, bs=28)
        c2 = card("Rare", "measure zero: a ray started at random is never exactly free", w=5.2, color=MUTED, bs=28)
        pts = trace(-0.37, 0.425, 0.0012, 60, 0.4); k = next(i for i, p in enumerate(pts) if p[2] == "d")       # k-1 wall collisions before the first visit to the disc
        c3 = card("But sticky", "neighbours stay close for a long time: this ray makes %d wall collisions before its first visit to the disc" % (k-1), w=5.2, color=GOLD, bs=28)
        col(c1, c2, c3, buff=.3).move_to(RIGHT*3.5+DOWN*.2)
        self.beat("Such a free orbit moves as in the empty hexagon of part two: no chaos. | "
                  "Free orbits are rare. They have measure zero.", c1, c2)
        p1 = tb.path(pts[:k], w=2); p2 = tb.path(pts[k-1:k+22], w=2)
        self.beat("But a ray that starts close to one stays close for a long time, | "
                  "and only then finds the disc. | "
                  "That slows the mixing down.",
                  RT(9, ray(p1)), RT(5, ray(p2)), c3)

    # ---------------------------------------------------------------- the disc grows; statement of the theorem
    def grow(self):
        self.sec("How large must the disc be?")
        C = LEFT*3.5+UP*.05; a = 2.55; hx = Table(a=a, r=0, c=C); R = ValueTracker(.4)
        disc = always_redraw(lambda: Circle(R.get_value()*a, color=GOLD, stroke_width=4, fill_color=BG, fill_opacity=1).move_to(C))
        F = xy("billiards_orbit_free.dat"); H = xy("billiards_orbit_hex.dat")
        fam = [F[1:8], [(0.47, -RHO), (0.47, RHO)], [(-0.47, -RHO), (-0.47, RHO)], trace(0.30, -RHO, PI/6, 6, 0), trace(0.14, -RHO, PI/6, 6, 0), H]
        orbs = VGroup()
        for pts in fam:
            m = hx.path(pts, color=CORAL, w=3.5 if pts is H else 2.5); m.fd = cdist(pts)
            m.add_updater(lambda m: m.set_stroke(color=CORAL if R.get_value() <= m.fd+1e-6 else MUTED, opacity=1 if R.get_value() <= m.fd+1e-6 else .22)); orbs.add(m)
        rl = rlabel(R).next_to(hx, DOWN, .3)
        q = T(r"How large must the disc be so that \textbf{no} free orbit is left?", 34, w=5.4).move_to(RIGHT*3.5+UP*2.0)
        self.beat("How large must the disc be, so that no free orbit is left? | "
                  "Let it grow. The triangles are swallowed first, then orbits bouncing between opposite sides, then one hexagon after another.",
                  [hx, disc, orbs, rl, q], RT(10, R.animate(rate_func=linear).set_value(.74)))
        last = pill(r"last free orbit at $r=0.74\,a$: the midpoint hexagon", CORAL, 26).move_to(RIGHT*3.5+UP*.5)
        self.beat("At zero point seven four, a single family is left: the hexagon through the midpoints of the six sides.", last)
        th1 = card("Theorem", r"In a regular hexagon of side $a$ with a centred disc of radius $r$, an orbit that never enters the disc exists if and only if $r\le\tfrac34\,a$.", w=5.6, bs=30)
        th2 = card(r"At $r=\tfrac34\,a$", "the only such orbit is the hexagon through the six side midpoints. It touches the disc.", w=5.6, color=TEAL, bs=30)
        col(th1, th2, buff=.35).move_to(RIGHT*3.5+UP*.2)
        self.beat("The theorem says where this ends. A free orbit exists if and only if the radius is at most three quarters of the side. | "
                  "At exactly three quarters, the only one is the midpoint hexagon, which touches the disc.",
                  [FadeOut(q), FadeOut(last), th1], [th2, R.animate.set_value(.75)])

    # ---------------------------------------------------------------- proof, first half
    def half1(self):
        self.sec("Proof, first half: the midpoint hexagon is free")
        C = LEFT*3.5+DOWN*.2; a = 2.85; tb = Table(a=a, r=0, c=C); R, vis = ValueTracker(.74), ValueTracker(0)
        disc = always_redraw(lambda: Circle(R.get_value()*a, color=GOLD, stroke_width=4, stroke_opacity=vis.get_value(), fill_color=BG, fill_opacity=vis.get_value()).move_to(C))
        mh = tb.path(xy("billiards_orbit_hex.dat"), color=CORAL, w=4); O = Dot(C, radius=.06, color=INK)
        mh.add_updater(lambda m: m.set_stroke(color=CORAL if R.get_value() < .7505 else MUTED))
        M0, M1, Fp = tb.p(0, -RHO), tb.p(.75, -RHO/2), tb.p(.375, -.75*RHO)
        r0 = Line(C, M0, color=TEAL, stroke_width=4); lr = M(r"\rho", size=36, color=TEAL).next_to(r0, LEFT, .15)
        tri = Polygon(C, M0, M1, color=TEAL, stroke_width=3, fill_color=TEAL, fill_opacity=.2); lr2 = M(r"\rho", size=36, color=TEAL).move_to(tb.p(.43, -.12))
        hgt = Line(C, Fp, color=LIME, stroke_width=4); l34 = M(r"\tfrac34", size=34, color=LIME).move_to(tb.p(.42, -.42))
        f1 = T(r"side 1, inradius $\rho=\tfrac{\sqrt3}{2}$", 30); f2 = T(r"equilateral triangle with side $\rho$", 30, TEAL)
        f3 = T(r"distance of the chord from the centre: $\ \tfrac{\sqrt3}{2}\,\rho=\tfrac34$", 30, LIME, w=5.6); col(f1, f2, f3, buff=.3).move_to(RIGHT*3.6+UP*1.9)
        self.beat("The proof has two halves. First, the midpoint hexagon. Take the side as one. | "
                  "A side's midpoint is at root three over two from the centre: the inradius, rho. | "
                  "Two neighbouring midpoints and the centre form an equilateral triangle with side rho.",
                  [tb, disc, mh, O], [r0, lr, f1], [tri, lr2, f2])
        self.beat("The chord between them is a side of that triangle, so its distance from the centre is the triangle's height: | "
                  "root three over two times rho. Three quarters.", [Create(hgt), l34], f3)
        six = VGroup(*[Line(C, C+.75*a*U(-60+60*k), color=LIME, stroke_width=2.5) for k in range(1, 6)])
        # inset: the chord and the edge of the disc, magnified 10 times
        IC = RIGHT*3.6+DOWN*1.75; W, Hh, s = 4.6, 2.1, 10*a; yc = IC[1]+.2
        def edge():
            r = R.get_value()*s; cy = yc-.75*s
            top = [np.array([IC[0]+x, cy+math.sqrt(r*r-x*x), 0]) for x in np.linspace(-W/2, W/2, 31)]
            return VGroup(Polygon(*top, IC+RIGHT*W/2+DOWN*Hh/2, IC+LEFT*W/2+DOWN*Hh/2, stroke_width=0, fill_color=BG, fill_opacity=1), VMobject(color=GOLD, stroke_width=4).set_points_as_corners(top))
        ins = VGroup(Rectangle(width=W, height=Hh, stroke_width=0, fill_color="#16233D", fill_opacity=1).move_to(IC), always_redraw(edge),
                     Line(IC+LEFT*W/2+UP*.2, IC+RIGHT*W/2+UP*.2, color=CORAL, stroke_width=5), Rectangle(width=W, height=Hh, color=MUTED, stroke_width=2).move_to(IC))
        cap = T("magnified 10 times", 22, MUTED).next_to(ins, DOWN, .15); lc = T("chord", 24, CORAL).move_to(IC+LEFT*1.6+UP*.75); ld = T("disc", 24, GOLD).move_to(IC+LEFT*1.6+DOWN*.75)
        st = [T(t, 26, c).move_to(IC+RIGHT*1.35+UP*.75) for t, c in (("free", TEAL), ("touches", GOLD), ("cut", CORAL))]
        for i, m in enumerate(st): m.add_updater(lambda m, i=i: m.set_opacity(1.0 if i == (0 if R.get_value() < .7495 else 1 if R.get_value() < .7505 else 2) else 0.0)); m.update()
        sqm = Square(.36, color=MUTED, stroke_width=2).move_to(Fp); ln = Line(sqm.get_right(), ins.get_left(), color=MUTED, stroke_width=1.5)
        rl = rlabel(R).next_to(tb, DOWN, .25)
        self.beat("All six chords pass at three quarters. | "
                  "A disc of radius zero point seven four leaves the orbit free. | "
                  "At zero point seven five it touches all six chords. | "
                  "At zero point seven six it cuts them.",
                  [FadeOut(tri), FadeOut(lr), FadeOut(lr2), FadeOut(r0), FadeOut(f1), FadeOut(f2), six],
                  [vis.animate.set_value(1), ins, cap, lc, ld, sqm, ln, rl, *st], RT(2.5, R.animate.set_value(.75)), RT(2.5, R.animate.set_value(.76)))

    # ---------------------------------------------------------------- proof, second half
    def half2(self):
        self.sec("Proof, second half: no other orbit is free")
        C = LEFT*3.5+DOWN*.25; a = 2.85; tb = Table(a=a, r=0, c=C); SX = RIGHT*3.55
        dc = dash(Circle(.75*a, color=MUTED, stroke_width=2.5).move_to(C), 48); dl = M(r"r\ge\tfrac34", size=30, color=MUTED).move_to(C+UP*1.25); O = Dot(C, radius=.06, color=INK)
        X, TH = ValueTracker(.28), ValueTracker(math.radians(50)); M0 = tb.p(0, -RHO)
        def P(): return np.array([X.get_value(), -RHO])
        def dirs(): t = TH.get_value(); return np.array([-math.sin(t), math.cos(t)]), np.array([math.sin(t), math.cos(t)])     # back along the arriving chord, along the leaving chord
        def rays():
            p = P(); di, do = dirs(); return VGroup(chord(tb.p(*hitw(p, di)), tb.p(*p)), chord(tb.p(*p), tb.p(*hitw(p, do))), Dot(tb.p(*p), radius=.07, color=INK))
        def perps():
            p = P(); g = VGroup()
            for d, c in zip(dirs(), (VIO, TEAL)):
                F = tb.p(*foot(p, d)); u = (C-F)/np.linalg.norm(C-F); g.add(Line(C, F, color=c, stroke_width=4.5), corner(F, u, np.array([d[0], d[1], 0.0])))
            return g
        def offs():
            Q = tb.p(max(X.get_value(), 1e-3), -RHO)
            return VGroup(Line(M0+DOWN*.17, Q+DOWN*.17, color=LIME, stroke_width=7), Line(M0+DOWN*.05, M0+DOWN*.29, color=LIME, stroke_width=3), Line(Q+DOWN*.05, Q+DOWN*.29, color=LIME, stroke_width=3))
        def angs():
            Q = tb.p(*P()); t = math.degrees(TH.get_value()); return VGroup(dash(Line(Q, Q+UP*1.5, color=MUTED, stroke_width=2.5), 9), ang(Q, 90-t, 90, .6), ang(Q, 90, 90+t, .7))
        def labels():
            lx = M(r"\xi", size=36, color=LIME); lx.add_updater(lambda m: m.move_to((M0+tb.p(*P()))/2+DOWN*.52))
            lt = M(r"\theta", size=32, color=BLUE_); lt.add_updater(lambda m: m.move_to(tb.p(*P())+.95*U(90-math.degrees(TH.get_value())/2)))
            l2 = M(r"\theta", size=32, color=BLUE_); l2.add_updater(lambda m: m.move_to(tb.p(*P())+1.05*U(90+math.degrees(TH.get_value())/2)))
            for m in (lx, lt, l2): m.update()
            return lx, lt, l2
        ry, pp, of_, an = always_redraw(rays), always_redraw(perps), always_redraw(offs), always_redraw(angs); lx, lt, l2 = labels()
        s1 = col(T(r"$\xi$: offset from the midpoint of the side, $|\xi|\le\tfrac12$", 28, LIME), T(r"$\theta$: angle between ray and normal", 28, BLUE_), buff=.2).move_to(SX+UP*2.45)
        self.beat("Now the converse. Let the radius be at least three quarters, and suppose some orbit is still free. Look at one of its wall collisions. | "
                  "Measure its offset from the midpoint of the side: at most one half. | "
                  "And call theta the angle between ray and normal.",
                  [tb, dc, dl, O, ry], [of_, lx, s1[0]], [an, lt, l2, s1[1]])
        s2 = col(T("distance of the two chords from the centre", 26, MUTED), M(r"\text{arriving:}\quad\rho\sin\theta-\xi\cos\theta", size=34, color=VIO),
                 M(r"\text{leaving:}\quad\rho\sin\theta+\xi\cos\theta", size=34, color=TEAL), buff=.22).move_to(SX+UP*.55)
        self.beat("The ray arrives along one chord and leaves along another. How far do they pass from the centre? | "
                  "From the midpoint, both would pass at rho sine theta. | "
                  "The offset pushes one chord out, by the offset times cosine theta, and pulls the other in by as much.",
                  [pp, s2[0]], RT(2.5, X.animate.set_value(0)), [RT(3, X.animate.set_value(.28)), s2[1], s2[2]])
        s3 = col(T("free orbit: both distances at least $r$", 26, MUTED), box(M(r"\rho\sin\theta-|\xi|\cos\theta\ \ge\ r\ \ge\ \tfrac34", size=36), GOLD, .2), buff=.22).move_to(SX+DOWN*1.75)
        self.beat("The orbit is free, so both distances are at least the radius. | "
                  "The correction is at most one half, less than the radius, so both chords pass the centre on the same side. The nearer one decides: | "
                  "rho sine theta, minus the offset times cosine theta, is at least three quarters.", s3[0], Indicate(pp, color=GOLD, scale_factor=1.06), s3[1])
        s4 = M(r"\sin\theta\ \ge\ \frac{3}{4\rho}=\frac{\sqrt3}{2}", size=34).move_to(SX+UP*.95); s5 = M(r"\theta\ \ge\ 60^\circ\ \text{ at every collision}", size=36, color=BLUE_).move_to(SX+DOWN*.15)
        cone = Sector(radius=1.35, start_angle=PI/6, angle=2*PI/3, arc_center=tb.p(.08, -RHO), stroke_width=0, fill_color=CORAL, fill_opacity=.22)
        self.beat("Drop the subtracted term: rho sine theta alone is at least three quarters. Rho is root three over two, so sine theta is at least root three over two. | "
                  "Theta is at least sixty degrees, at every collision.",
                  [FadeOut(s1), FadeOut(s2), s3.animate.move_to(SX+UP*2.35), s4], [s5, cone, RT(2.5, X.animate.set_value(.08), TH.animate.set_value(math.radians(66)))])
        nxt = trace(.08, -RHO, PI/6, 6, 0); go = VGroup(*[chord(tb.p(*A[:2]), tb.p(*B[:2])) for A, B in zip(nxt[1:-1], nxt[2:])])
        turn = Arc(radius=.5, start_angle=-.3*PI, angle=1.6*PI, arc_center=C, color=TEAL, stroke_width=4).add_tip(tip_length=.2, tip_width=.2)
        self.beat("The chord that leaves one collision arrives at the next, and all chords pass the centre on the same side. | "
                  "So the orbit goes round the centre in one sense.",
                  [FadeOut(pp), FadeOut(of_), FadeOut(lx), RT(1.5, TH.animate.set_value(PI/3))], [RT(5, LaggedStart(*[FadeIn(g) for g in go], lag_ratio=.6)), turn])
        # one chord and the two sides it joins
        def joint(xiA, thA):
            A = np.array([xiA, -RHO]); d = np.array([math.sin(thA), math.cos(thA)]); B = hitw(A, d); k = max(range(6), key=lambda k: B @ U(60*k+30)[:2]); nb = 60*k+210
            ab = math.degrees(math.atan2(A[1]-B[1], A[0]-B[0])); df = (ab-nb+180) % 360-180; t = math.degrees(thA); Af, Bf = tb.p(*A), tb.p(*B)
            g = VGroup(chord(Af, Bf), dash(Line(Af, Af+UP*1.3, color=MUTED, stroke_width=2.5), 8), dash(Line(Bf, Bf+1.3*U(nb), color=MUTED, stroke_width=2.5), 8),
                       ang(Af, 90-t, 90, .75), ang(Bf, nb, nb+df, .75), M(r"\theta", size=32, color=BLUE_).move_to(Af+1.1*U(90-t/2)), M(r"\theta'", size=32, color=BLUE_).move_to(Bf+1.1*U(nb+df/2)))
            return g, Af, Bf, t, (nb+df) % 360
        j1, A1, B1, t1, b1 = joint(-.35, math.radians(64)); Cc = tb.p(.5, -RHO)
        tr1 = VGroup(Polygon(A1, Cc, B1, stroke_width=0, fill_color=GOLD, fill_opacity=.28), ang(Cc, 60, 180, .35, GOLD), ang(A1, 0, 90-t1, .45, LIME), ang(B1, b1, 240, .45, LIME))
        l120 = M(r"120^\circ", size=30, color=GOLD).move_to(Cc+.66*U(120))
        s6 = M(r"(90^\circ-\theta)", "+", r"(90^\circ-\theta')", "+", r"120^\circ", r"=180^\circ", size=30); s6[0].set_color(LIME); s6[2].set_color(LIME); s6[4].set_color(GOLD)
        s6b = M(r"\theta+\theta'=120^\circ", size=38); s6g = col(s6, s6b, buff=.3, edge=ORIGIN).move_to(SX+DOWN*1.75)
        self.beat("Now take one chord, and the two sides it joins. | "
                  "If they are neighbours, the chord cuts off a corner of one hundred and twenty degrees. The other two angles of that triangle add up to sixty. | "
                  "Measured from the normals instead of the walls, theta and theta prime add up to one hundred and twenty.",
                  [FadeOut(ry), FadeOut(an), FadeOut(lt), FadeOut(l2), FadeOut(go), FadeOut(turn), FadeOut(cone), FadeOut(dc), FadeOut(dl), j1], [tr1, l120, s6], s6b)
        j2, A2, B2, t2, b2 = joint(-.1, math.radians(25)); D = tb.p(1.5, -RHO)
        tr2 = VGroup(Polygon(A2, D, B2, stroke_width=0, fill_color=CORAL, fill_opacity=.16), dash(Line(Cc, D, color=GOLD, stroke_width=3), 14), dash(Line(tb.p(1, 0), D, color=GOLD, stroke_width=3), 14),
                     ang(D, 120, 180, .6, GOLD), ang(A2, 0, 90-t2, .4, LIME), ang(B2, b2, 300, .4, LIME))
        l60 = M(r"60^\circ", size=30, color=GOLD).move_to(D+1.1*U(150))
        g = grid([["the chord joins", r"$\theta+\theta'$"], ["neighbouring sides", r"$120^\circ$"], ["sides with one between", r"$60^\circ$"], ["opposite sides", r"$0^\circ$"]], size=28).move_to(SX+DOWN*1.7)
        no = VGroup(*[Line(g[i].get_left()+LEFT*.1, g[i+1].get_right()+RIGHT*.1, color=CORAL, stroke_width=4) for i in (5, 7)]); ok = M(r"\checkmark", size=34, color=TEAL).next_to(g[4], RIGHT, .35)
        self.beat("If the chord skips a side, the walls meet at only sixty degrees, and the sum is sixty. For opposite sides it is zero. | "
                  "But each angle is at least sixty, so the sum is at least one hundred and twenty. A free chord cannot skip a side.",
                  [FadeOut(j1), FadeOut(tr1), FadeOut(l120), FadeOut(s6g), j2, tr2, l60, g], [no, ok])
        X.set_value(.22); TH.set_value(PI/3); ry, pp, of_, an = always_redraw(rays), always_redraw(perps), always_redraw(offs), always_redraw(angs); lx, lt, l2 = labels()
        o6 = always_redraw(lambda: tb.path(trace(max(X.get_value(), 0.0), -RHO, PI/6, 6, 0), w=2.5, op=.55))       # the orbit with sixty degrees at every wall
        s7 = M(r"\theta=\theta'=60^\circ\ \text{ at every collision}", size=36, color=BLUE_).move_to(SX+UP*.75)
        self.beat("So every chord joins neighbouring sides. The two angles add up to one hundred and twenty, and neither is below sixty: | "
                  "both are exactly sixty degrees.",
                  [FadeOut(j2), FadeOut(tr2), FadeOut(l60), FadeOut(g), FadeOut(no), FadeOut(ok), FadeOut(s4), FadeOut(s5), dc, dl, o6], [s7, ry, pp, of_, an, lx, lt, l2])
        s8 = M(r"\tfrac34-\tfrac{|\xi|}{2}\ \ge\ r\ \ge\ \tfrac34", size=38).move_to(SX+DOWN*.85); s9 = box(M(r"\xi=0,\qquad r=\tfrac34", size=40, color=TEAL), TEAL, .22).move_to(SX+DOWN*2.35)
        self.beat("Put sixty degrees into the inequality. Rho sine theta is three quarters, cosine theta is one half: | "
                  "three quarters, minus half the offset, is at least the radius, which is at least three quarters. | "
                  "So the offset is zero, and the radius exactly three quarters.",
                  Indicate(s3[1], color=GOLD, scale_factor=1.06), s8, [s9, RT(2.5, X.animate.set_value(0))])
        mh = tb.path(xy("billiards_orbit_hex.dat"), color=CORAL, w=4); d76 = Circle(.76*a, color=GOLD, stroke_width=4, fill_color=BG, fill_opacity=1).move_to(C)
        ours = tb.path(xy("billiards_orbit_ours.dat"), w=2); qed = pill(r"every orbit meets the disc if and only if $r>\tfrac34\,a$", TEAL, 28).move_to(SX+DOWN*2.35)
        self.play(*[FadeOut(m) for m in (ry, pp, of_, an, lx, lt, l2, o6)], run_time=.5)
        self.beat("A free orbit hits every side at its midpoint, at sixty degrees: it is the midpoint hexagon, | "
                  "and it is free only up to three quarters. | "
                  "Above that, every orbit meets the disc again and again. | "
                  "That proves the theorem.",
                  RT(4, ray(mh)), [FadeOut(dc), FadeOut(dl), FadeOut(O), FadeIn(d76), mh.animate.set_stroke(color=MUTED, opacity=.45)], RT(8, ray(ours)), [FadeOut(s9), qed])

    # ---------------------------------------------------------------- square and triangle
    def others(self):
        self.sec("Square and triangle")
        Ls = 3.0; Cs = LEFT*4.6+UP*1.1; sq = Square(Ls, color=GOLD, stroke_width=4, fill_color="#16233D", fill_opacity=1).move_to(Cs); f1, f2 = ValueTracker(.55), ValueTracker(.55)
        dsq = always_redraw(lambda: Circle(f1.get_value()*.5*Ls, color=GOLD, stroke_width=4, fill_color=BG, fill_opacity=1).move_to(Cs))
        bo = VMobject(color=CORAL, stroke_width=3.5).set_points_as_corners([Cs+Ls*np.array([.44, y, 0]) for y in (-.5, .5, -.5, .5, -.5, .5, -.5)])
        self.beat("And other tables? | "
                  "Take a square. An orbit that bounces between two opposite sides, close to a third, stays almost one inradius from the centre. | "
                  "To block it, the disc would have to reach the wall.", [sq, dsq], RT(7, ray(bo)), RT(3, f1.animate.set_value(.84)))
        Lt = 3.8; Ct = UP*.45; ri = 1/(2*S3); V = [(-.5, -ri), (.5, -ri), (0, 2*ri)]; h = .045
        tr = Polygon(*[Ct+Lt*np.array([x, y, 0]) for x, y in V], color=GOLD, stroke_width=4, fill_color="#16233D", fill_opacity=1)
        dtr = always_redraw(lambda: Circle(f2.get_value()*ri*Lt, color=GOLD, stroke_width=4, fill_color=BG, fill_opacity=1).move_to(Ct))
        to = VMobject(color=CORAL, stroke_width=3.5).set_points_as_corners([Ct+Lt*np.array([p[0], p[1], 0]) for p in ptrace(V, (-.5+h/S3, -ri+h), (1, 0), 12)])
        self.beat("In an equilateral triangle, | "
                  "orbits that run parallel and close to the sides do the same. | "
                  "No disc at the centre meets every orbit.",
                  [tr, dtr], RT(6, ray(to)), RT(2.5, f2.animate.set_value(.82)))
        hx = Table(a=1.6, r=.76, c=RIGHT*4.6+UP*1.1); oh = hx.path(xy("billiards_orbit_ours.dat"), w=1.5)
        cap = T("largest distance from the centre that a free orbit keeps (side 1)", 26, MUTED).move_to(DOWN*1.25)
        def two(a, b, c, x): return col(T(a, 26, c), T(b, 26), buff=.16, edge=ORIGIN).move_to(RIGHT*x+DOWN*2.1)
        n1 = two("search: 0.4999", r"limit: $\tfrac12$ = inradius", CORAL, -4.6); n2 = two("search: 0.2886", "limit: 0.2887 = inradius", CORAL, 0)
        n3 = two("search: 0.7499", r"limit: $\tfrac34$; inradius 0.866", TEAL, 4.6)
        fin = pill("Of the three regular polygons that tile the plane, only the hexagon can be closed.", TEAL, 28).move_to(DOWN*3.25)
        self.beat("A search over lattice directions found free orbits out to zero point four nine nine nine of the side in the square, and zero point two eight eight six in the triangle: the inradius, up to the spacing of the starting points. | "
                  "In the hexagon: zero point seven four nine nine, against the exact three quarters. | "
                  "Of the three regular polygons that tile the plane, only the hexagon can be closed.", [cap, n1, n2], [hx, oh, n3], fin)

    # ---------------------------------------------------------------- runs between disc visits
    def runs(self):
        self.sec("Runs between two visits to the disc")
        d = dat("billiards_runs.dat"); k = d["k"]
        g = graph(k, d["poster"], w=5.8, h=3.9, color=CORAL, logx=True, logy=True, xr=(1, 1e4), yr=(1e-5, 1), xl="wall collisions $k$ between two visits to the disc", yl="share of visits with more than $k$")
        g.to_edge(LEFT, buff=.3).shift(DOWN*.25); c2p = lambda x, y: g.ax.c2p(math.log10(x), math.log10(y)); gax, gcv, glab = gparts(g)
        pd = curve(g, k, d["poster"], CORAL, dots=True); k2 = dash(curve(g, [8, 256], [6/64, 6/256**2], MUTED, sw=2.5), 16); lk = M(r"k^{-2}", size=26, color=MUTED).move_to(c2p(100, 4e-3))
        lp = M(r"r=0.40\,a", size=28, color=CORAL).move_to(c2p(40, .25))
        od = curve(g, k[:2], d["ours"][:2], TEAL, dots=True); ol = VGroup(curve(g, k[:2], d["ours"][:2], TEAL), dash(Line(c2p(2, d["ours"][1]), c2p(3, 1e-5), color=TEAL, stroke_width=3), 10))
        lo = M(r"r=0.76\,a", size=28, color=TEAL).move_to(c2p(12, 3e-4))
        mk = VGroup(Line(c2p(8437, 1e-5), c2p(8437, 1e-5)+UP*.6, color=CORAL, stroke_width=5)); lm = T("longest run: 8437", 24, CORAL).next_to(mk, UP, .1).shift(LEFT*.9)
        cap = T(r"$10^7$ visits to the disc", 26, MUTED).move_to(RIGHT*4.1+UP*2.5)
        c1 = card(r"Poster's table, $r=0.40\,a$", r"power-law tail with slope $-2.03$; longest run 8437 wall collisions", w=4.5, color=CORAL, bs=28)
        c2 = card(r"Design, $r=0.76\,a$", "no run longer than 3", w=4.5, color=TEAL, bs=28); col(c1, c2, buff=.4).move_to(RIGHT*4.1+DOWN*.2)
        self.beat("What does a free orbit cost? Count the wall collisions between two visits to the disc, over ten million visits. | "
                  "In the poster's table, the share of long runs falls only as a power law, with slope minus two point zero three. | "
                  "The longest run had eight thousand four hundred and thirty-seven wall collisions. | "
                  "At zero point seven six, none was longer than three.",
                  [gax, glab, cap], [RT(4, Create(gcv, rate_func=linear)), pd, k2, lk, lp], [mk, lm, c1], [od, ol, lo, c2])

    def memory(self):
        self.sec("Memory of the angle")
        d = dat("billiards_memory.dat"); n = d["n"]
        g = graph(n, [abs(v) for v in d["pa"]], w=5.8, h=3.9, color=CORAL, logx=True, logy=True, xr=(1, 256), yr=(1e-6, 1), xl="lag in wall collisions", yl="autocorrelation of $|p|$")
        g.to_edge(LEFT, buff=.3).shift(DOWN*.25); c2p = lambda x, y: g.ax.c2p(math.log10(x), math.log10(y)); gax, gcv, glab = gparts(g)
        pb = curve(g, n, [abs(v) for v in d["pb"]], TEAL); pbd = curve(g, n, [abs(v) for v in d["pb"]], TEAL, dots=True); pad = curve(g, n, [abs(v) for v in d["pa"]], CORAL, dots=True)
        nz = dash(Line(c2p(1, 1.8e-4), c2p(1000, 1.8e-4), color=MUTED, stroke_width=2.5), 30); ln = T("noise", 22, MUTED).next_to(c2p(1000, 1.8e-4), UL, .08)
        la = M(r"r=0.40\,a", size=28, color=CORAL).move_to(c2p(25, 1e-1)); lb = M(r"r=0.76\,a", size=28, color=TEAL).move_to(c2p(4, 2e-5))
        ring = Circle(.14, color=INK, stroke_width=3).move_to(c2p(64, abs(d["pa"][n.index(64)]))); lr = T("0.0039 at lag 64", 22, INK).next_to(ring, UR, .05)
        l16 = dash(Line(c2p(16, 1e-6), c2p(16, 1.8e-4), color=TEAL, stroke_width=3), 8); t16 = T("lag 16", 22, TEAL).next_to(c2p(16, 4e-6), RIGHT, .12)
        cap = T(r"$|p|$: sine of the angle at a wall collision, without its sign", 26, MUTED, w=4.9).move_to(RIGHT*4.1+UP*2.35)
        c1 = card(r"Poster's table, $r=0.40\,a$", r"after 64 wall collisions a correlation of $3.9\times10^{-3}$ is left: 20 times the noise level $1.8\times10^{-4}$", w=4.5, color=CORAL, bs=28)
        c2 = card(r"Design, $r=0.76\,a$", "lost in the noise after about 16 wall collisions", w=4.5, color=TEAL, bs=28); col(c1, c2, buff=.4).move_to(RIGHT*4.1+DOWN*.75)
        self.beat("The consequence is memory. Take the sine of the angle at each wall collision, as a positive number. How much does it say about itself later? | "
                  "In the poster's table, after sixty-four wall collisions, a correlation of zero point zero zero three nine is left: twenty times the noise level. | "
                  "With the large disc, it is lost in the noise after about sixteen.",
                  [gax, glab, nz, ln, cap], [RT(4, Create(gcv, rate_func=linear)), pad, la, ring, lr, c1], [RT(3, Create(pb, rate_func=linear)), pbd, lb, l16, t16, c2])

    # ---------------------------------------------------------------- the price of a large disc
    def price(self):
        self.sec("The price of a large disc")
        a = 2.2; t1 = Table(a=a, r=.76, c=LEFT*2.45+DOWN*.15); t2 = Table(a=a, r=.84, c=RIGHT*2.45+DOWN*.15)
        l1 = M(r"r=0.76\,a", size=34, color=TEAL).next_to(t1, DOWN, .2); l2 = M(r"r=0.84\,a", size=34, color=CORAL).next_to(t2, DOWN, .2)
        nk = VGroup(*[VGroup(T("neck", 26, LIME).move_to(t.p(0, RHO)+UP*.55), Line(t.p(0, RHO)+UP*.35, t.p(0, (RHO+t.r)/2), color=LIME, stroke_width=2.5)) for t in (t1, t2)])
        o1 = t1.orbit(.93, .02, 2.45, 40, color=TEAL, w=2); o2 = t2.orbit(.93, .02, 2.45, 40, color=CORAL, w=2)
        self.beat("Why not a larger disc still? It has a price. | "
                  "Only a narrow neck is left between the disc and each side. The table falls into six corner pockets, and a ray stays in its corner for a while.",
                  [t1, t2, l1, l2, nk], RT(10, ray(o1, rad=.06), ray(o2, rad=.06)))
        d = dat("billiards_memory.dat"); n = d["n"]; both = VGroup(t1, t2, l1, l2, nk, o1, o2)
        g = graph(n, d["ub"], w=4.4, h=2.9, color=TEAL, logx=True, logy=True, xr=(1, 256), yr=(1e-4, 1), xl="lag in wall collisions", yl="correlation of the corner")
        g.to_edge(RIGHT, buff=.45).shift(UP*.75); c2p = lambda x, y: g.ax.c2p(math.log10(x), math.log10(y)); uc = curve(g, n, d["uc"], CORAL); gax, gcv, glab = gparts(g)
        la = M(r"0.84\,a", size=26, color=CORAL).move_to(c2p(400, .02)); lb = M(r"0.76\,a", size=26, color=TEAL).move_to(c2p(4, 6e-3))
        cap = T("wall collisions until the corner is forgotten", 26, MUTED).move_to(LEFT*3.35+DOWN*.95); bars = VGroup()
        for i, (r, v, c) in enumerate((("0.76", 5, TEAL), ("0.80", 12, GOLD), ("0.84", 38, CORAL))):
            y = -1.6-.66*i; lab = M(r"%s\,a" % r, size=28, color=c).move_to([-6.1, y, 0]); b = Rectangle(width=v*.115, height=.36, stroke_width=0, fill_color=c, fill_opacity=.9).move_to([-5.45, y, 0], LEFT)
            bars.add(VGroup(lab, b, M("%d" % v, size=30, color=c).next_to(b, RIGHT, .2)))
        self.beat("Measured by the position along the wall, | "
                  "the memory of the corner decays over five wall collisions at zero point seven six, | "
                  "twelve at zero point eight, | "
                  "and thirty-eight at zero point eight four.",
                  [both.animate.scale(.7).move_to(LEFT*3.5+UP*1.2), gax, glab, gcv, uc, la, lb, cap], *[[bb[0], GrowFromEdge(bb[1], LEFT), bb[2]] for bb in bars])

    # ---------------------------------------------------------------- the choice of the radius
    def choice(self):
        self.sec("The choice of the radius")
        x = lambda r: -5.7+(r-.70)/.18*11.4; y0 = 1.0; pt = lambda r, dy=0: np.array([x(r), y0+dy, 0])
        axis = Line(pt(.70), pt(.88), color=MUTED, stroke_width=3); ticks = VGroup(*[Line(pt(r, -.1), pt(r, .1), color=MUTED, stroke_width=3) for r in (.70, .75, .76, .80, .84, RHO)])
        tl = VGroup(M("0.70", size=26, color=MUTED).next_to(pt(.70), DOWN, .2), M(r"\tfrac34", size=28).next_to(pt(.75), DOWN, .2), M("0.76", size=26, color=TEAL).next_to(pt(.76), DOWN, .2).shift(RIGHT*.2),
                    M("0.80", size=26, color=MUTED).next_to(pt(.80), DOWN, .2), M("0.84", size=26, color=MUTED).next_to(pt(.84), DOWN, .2),
                    T(r"0.866: the disc touches the sides", 22, MUTED).next_to(pt(RHO), DOWN, .7).shift(LEFT*.3), M("r/a", size=28, color=MUTED).next_to(pt(.88), UP, .2))
        band = lambda r0, r1, c, o: Rectangle(width=x(r1)-x(r0), height=.45, stroke_width=0, fill_color=c, fill_opacity=o).move_to(pt((r0+r1)/2, .225))
        b1 = band(.70, .75, CORAL, .6); b2 = band(.75, .77, TEAL, .85); b3 = VGroup(*[band(.77+.012*i, .782+.012*i, VIO, .12+.09*i) for i in range(8)])
        n1 = T("free orbits", 28, CORAL).next_to(b1, UP, .15); n3 = T("the corner is remembered longer and longer", 26, VIO).next_to(b3, UP, .15)
        ar = Arrow(pt(.76, 1.25), pt(.76, .5), color=TEAL, stroke_width=5, buff=0, max_tip_length_to_length_ratio=.25); n2 = T(r"design: $r=0.76\,a$", 28, TEAL).next_to(ar, UP, .1)
        self.beat("So the best radius is just above three quarters: | "
                  "large enough that no orbit is free, | "
                  "small enough that the necks stay open.",
                  [axis, ticks, tl], [b1, n1], [b2, b3, n3, ar, n2])
        # the margin in radius at a side of 30 um, to scale
        xl, xr, yb = -4.4, 3.6, -1.75; bar = Rectangle(width=xr-xl, height=.5, stroke_width=0, fill_color=TEAL, fill_opacity=.45).move_to([(xl+xr)/2, yb, 0])
        e1 = Line([xl, yb-.5, 0], [xl, yb+.5, 0], color=INK, stroke_width=4); e2 = Line([xr, yb-.5, 0], [xr, yb+.5, 0], color=TEAL, stroke_width=4)
        t1 = T(r"$22.5\um$: limit of the theorem", 26).move_to([xl-.2, yb-.85, 0], LEFT); t2 = T(r"$22.8\um$: the disc", 26, TEAL).move_to([xr+.2, yb-.85, 0], RIGHT)
        hd = T(r"side $a=30\um$", 28, MUTED).move_to([xl+1.0, yb+1.5, 0])
        da = DoubleArrow([xl, yb+.75, 0], [xr, yb+.75, 0], color=TEAL, stroke_width=3, buff=0, tip_length=.2); tm = T(r"margin $0.3\um$ = 300 nm", 28, TEAL).next_to(da, UP, .12)
        er = Rectangle(width=(xr-xl)*5/300, height=.5, stroke_width=0, fill_color=CORAL, fill_opacity=1).move_to([xl, yb, 0], LEFT)
        te = T("wall errors assumed in later parts: 1 nm of roughness, 5 nm at the corners", 24, CORAL).move_to([xl+3.2, yb-1.45, 0]); ea = Line(te.get_corner(UL)+RIGHT*.3+UP*.05, er.get_bottom()+DOWN*.03, color=CORAL, stroke_width=2)
        self.beat("The design takes zero point seven six. With a side of thirty micrometres, the disc has a radius of twenty-two point eight micrometres. The theorem asks for more than twenty-two point five. | "
                  "The margin is zero point three micrometres, three hundred nanometres. Later parts assume wall errors of a few nanometres.",
                  [bar, e1, e2, t1, t2, hd], [da, tm, er, te, ea])

    def feeds(self):
        self.sec("Why the cavity has six feeds")
        a = 1.9; tb = Table(a=a, r=.76, c=LEFT*2.8+DOWN*.25)
        share = [.451, .193, .062, .038, .062, .194]       # results/billiard/memory.txt, r = 0.76: share of the light per corner, the entry first
        def pocket(k, o):
            pts = [tb.c+a*.76*U(60*k+t) for t in np.linspace(-30, 30, 13)]+[tb.c+a*RHO*U(60*k+30), tb.c+a*U(60*k), tb.c+a*RHO*U(60*k-30)]
            return Polygon(*pts, stroke_width=0, fill_color=GOLD, fill_opacity=o)
        pk = VGroup(*[pocket(k, .12+.88*s/share[0]) for k, s in enumerate(share)])
        pl = VGroup(*[T(r"%d\,\%%" % round(100*s), 32 if k in (0, 3) else 26, GOLD if k in (0, 3) else MUTED).move_to(tb.c+1.75*a*U(60*k)) for k, s in enumerate(share)])
        fd = VGroup(*[Arrow(tb.c+1.4*a*U(60*k), tb.c+1.03*a*U(60*k), color=GOLD if k == 0 else BLUE_, stroke_width=6, buff=0, max_tip_length_to_length_ratio=.4) for k in range(6)])
        bun = VGroup(*[tb.path(wallcut(trace(.972, .004, math.radians(180+11*(j+.37)), 40, .76), 8), color=GOLD, w=1.3, op=.75) for j in range(-4, 4)])
        c1 = card("In the chip", "light lasts for about 8 wall collisions (part 5)", w=4.6, color=MUTED, bs=28)
        c2 = card("Followed as rays", r"45\,\% of the light of one feed ends in its own corner, 4\,\% in the opposite one", w=4.6, color=GOLD, bs=28)
        c3 = card("Therefore", "six feeds, one at each corner", w=4.6, color=BLUE_, bs=28); col(c1, c2, c3, buff=.3).move_to(RIGHT*3.9+DOWN*.2)
        self.beat("One consequence reaches the chip. | "
                  "As part five will show, light lasts there for only about eight wall collisions: | "
                  "too short to forget the corner. Followed as rays, forty-five percent of the light from one feed ends in its own corner, and four percent in the opposite one. | "
                  "Hence six feeds, one at each corner.",
                  [tb, fd[0]], [RT(5, *[Create(b, rate_func=linear) for b in bun]), c1], [bun.animate.set_stroke(opacity=.25), pk, pl, c2], [fd[1:], c3])
