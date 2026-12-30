from common import *

# ---------------- helpers of this part ----------------
def dense(tb, pts, step=.02):
    """polyline through the collision points in pieces of about equal length (so that it is drawn at uniform speed); also the share of the path at each collision"""
    P, idx = [tb.p(pts[0][0], pts[0][1])], [0]
    for a, b in zip(pts[:-1], pts[1:]):
        A, B = tb.p(a[0], a[1]), tb.p(b[0], b[1]); n = max(1, int(round(np.linalg.norm(B-A)/(step*tb.a))))
        P += [A+(B-A)*j/n for j in range(1, n+1)]; idx.append(len(P)-1)
    return P, [i/(len(P)-1) for i in idx]
def cut(pts, L):
    """the first L (table units) of an orbit from trace()"""
    out = [pts[0]]
    for a, b in zip(pts[:-1], pts[1:]):
        d = math.hypot(b[0]-a[0], b[1]-a[1])
        if d >= L: out.append((a[0]+(b[0]-a[0])*L/d, a[1]+(b[1]-a[1])*L/d, "e")); return out
        out.append(b); L -= d
    return out
def plen(pts): return sum(math.hypot(b[0]-a[0], b[1]-a[1]) for a, b in zip(pts[:-1], pts[1:]))
def ray(tb, pts, tr=None, color=BLUE_, w=2.5, op=1.0):
    """a ray of table tb; with a ValueTracker tr it shows the share tr of its length.  .f[k] = share of the path at collision k"""
    P, f = dense(tb, pts); m = VMobject(color=color, stroke_width=w, stroke_opacity=op); m.set_points_as_corners(P); m.f = f
    if tr is not None:
        full = m.copy(); m.add_updater(lambda x: x.pointwise_become_partial(full, 0, min(max(tr.get_value(), 1e-4), 1))); m.update()
    return m
def head(r, color=INK, rad=.07):
    d = Dot(radius=rad, color=color); d.add_updater(lambda x: x.move_to(r.get_end())); d.update(); return d
def when(m, tr, f):
    """m is shown once the tracker has passed f"""
    m.add_updater(lambda x: x.set_opacity(1 if tr.get_value() >= f else 0)); m.update(); return m
def auto(secs):
    """a tracker that runs from 0 to 1 in secs seconds by itself (add it to the scene)"""
    t = ValueTracker(0); t.add_updater(lambda x, dt: x.increment_value(dt/secs) if x.get_value() < 1 else None); return t
def quick(m, a=0., b=.2): return FadeIn(m, shift=UP*.12, rate_func=squish_rate_func(smooth, a, b))
def arr(a, b, color=MUTED, w=3): return Arrow(a, b, color=color, stroke_width=w, buff=.06, max_tip_length_to_length_ratio=.45, max_stroke_width_to_length_ratio=12)
def elbow(p, q, r, color=TEAL, tip_last=True):
    p, q, r = [np.array(v, float) for v in (p, q, r)]
    return VGroup(Line(p, q, color=color, stroke_width=3), Arrow(q, r, color=color, stroke_width=3, buff=0, max_tip_length_to_length_ratio=.2))
def framed(name, h):
    im = image(name, h); return Group(im, Rectangle(width=im.width+.05, height=im.height+.05, stroke_color=MUTED, stroke_width=2).move_to(im))
def at(g, fx, fy):
    """point of a framed picture at the shares (fx, fy) from its top left corner"""
    im = g[0]; return im.get_center()+np.array([(fx-.5)*im.width, (.5-fy)*im.height, 0])
def stamp(text="PROPOSED", size=40):
    b = box(T(r"\textbf{%s}" % text, size, CORAL), CORAL, buff=.16, fill=BG); b[0].set_fill(BG, .9); return b.rotate(10*DEGREES)
def hgrid(z, cell=.34, color=GOLD):
    """a matrix of complex numbers (10 rows, 6 columns) as small arrows"""
    g = VGroup()
    for i in range(10):
        for j in range(6):
            L = min(abs(z[i, j]), 1.5)*cell*.36+.03; an = np.angle(z[i, j]); c = np.array([j*cell, -i*cell, 0]); v = L*np.array([math.cos(an), math.sin(an), 0])
            g.add(Arrow(c-v, c+v, buff=0, stroke_width=2.2, color=color, max_tip_length_to_length_ratio=.4, max_stroke_width_to_length_ratio=30))
    return g
def tile(n, name, icon, w=3.05, h=2.55):
    c = VGroup(icon.scale(1.3), T(r"\textbf{Part %d}" % n, 24, GOLD), T(name, 24, w=2.7)).arrange(DOWN, buff=.16)
    r = RoundedRectangle(corner_radius=.12, width=w, height=h, stroke_color=MUTED, stroke_width=2, fill_color=PANEL, fill_opacity=1).move_to(c)
    g = VGroup(r, c); g.r = r; return g

MID = [(0, -S3/2), (.75, -S3/4), (.75, S3/4), (0, S3/2), (-.75, S3/4), (-.75, -S3/4), (0, -S3/2)]      # the hexagon through the six side midpoints

class S01(Talk):
    num, title, sub = 1, "A key from chaos", "the idea, the device, its limits, and a map of the film"
    def wipe(self, *keep, rt=.6):
        for m in list(self.mobjects):
            if isinstance(m, ValueTracker): self.remove(m); continue
            if m in keep: continue
            for x in m.get_family(): x.clear_updaters()
        super().wipe(*keep, rt=rt)
    def construct(self):
        rng = np.random.default_rng(2018)
        self.opening("This film is about a chip that takes a secret key from chaotic light. In this first part we ask what a device key is, how a game of billiards can give one, and what the design can promise and what it cannot.")

        # ---------------------------------------------------------------- 0
        self.sec("Before we begin")
        tb = Table(a=2.3, r=.76, c=LEFT*3.9+DOWN*.35); tr = auto(24); ry = ray(tb, trace(-.2, -S3/2+1e-9, 1.2, 100, .76), tr, w=2)
        c1 = card("Theory and simulation", r"No chip has been made.\\[3pt] Nothing has been measured.", w=5.0, color=CORAL).move_to(RIGHT*3.3+UP*1.75).align_to([1.0, 0, 0], LEFT)
        c2 = card("Authors", r"Advay Koranne, as a student at Catlin Gabel School\\[5pt] Sandeep Koranne, Technical Fellow, Siemens", w=5.0, color=GOLD, bs=28).move_to(RIGHT*3.3+DOWN*.75)
        c3 = pill("concept and first simulations: 2018", TEAL, 26).move_to(RIGHT*3.3+DOWN*2.75)
        for c in (c2, c3): c.align_to(c1, LEFT)
        self.play(FadeIn(tb), run_time=.5); self.add(tr, ry, head(ry))
        self.beat("First, a plain statement. Everything in this film is theory and simulation. | No chip has been made, and nothing has been measured. Every result is proved or computed, and some inputs are assumed. | The work is by Advay Koranne, who did it as a student at Catlin Gabel School, and Sandeep Koranne, a Technical Fellow at Siemens. | The idea and the first simulations date from two thousand and eighteen.",
                  c1, Circumscribe(c1, color=CORAL, buff=.08), c2, c3)

        # ---------------------------------------------------------------- 1
        self.sec("A stored key and a device key")
        bits = "101100111010"
        cells = VGroup(*[VGroup(Square(.46, color=MUTED, stroke_width=2, fill_color=PANEL, fill_opacity=1), T(b, 24)) for b in bits]).arrange(RIGHT, buff=.04).move_to(LEFT*3.6+UP*1.2)
        t1 = T(r"\textbf{Stored key}", 32, CORAL).move_to(LEFT*3.6+UP*2.5); m1 = T("a key in memory", 24, MUTED).next_to(cells, UP, .2)
        probe = Arrow(cells[0].get_bottom()+DOWN*1.1, cells[0].get_bottom()+DOWN*.05, color=CORAL, buff=0, stroke_width=5)
        rd = T("can be read from memory", 28, CORAL).move_to(LEFT*3.6+DOWN*.75)
        t2 = T(r"\textbf{Device key}", 32, TEAL).move_to(RIGHT*3.5+UP*2.5)
        chip = RoundedRectangle(corner_radius=.15, width=5.4, height=2.9, stroke_color=MUTED, stroke_width=2.5, fill_color=PANEL, fill_opacity=1).move_to(RIGHT*3.5+UP*.55)
        cav = Table(a=.85, r=.76, c=RIGHT*2.2+UP*.55, w=3)
        lens = Circle(.95, color=INK, stroke_width=2.5, fill_color=BG, fill_opacity=1).move_to(RIGHT*4.85+UP*.55)
        zp = cav.p(.75, S3/4); zl = VGroup(*[Line(zp, lens.get_center()+.95*np.array([math.cos(a), math.sin(a), 0]), color=INK, stroke_width=1.2) for a in (PI/2+.25, -PI/2-.25)])
        xs = np.linspace(-.8, .8, 41); wob = np.cumsum(rng.normal(0, .035, 41)); wob -= np.linspace(wob[0], wob[-1], 41)
        ideal = DashedLine(lens.get_center()+LEFT*.8, lens.get_center()+RIGHT*.8, color=MUTED, stroke_width=2, dash_length=.08)
        rough = VMobject(color=GOLD, stroke_width=4); rough.set_points_as_corners([lens.get_center()+np.array([x, y, 0]) for x, y in zip(xs, wob)])
        zt = T("wall: errors of nanometres", 20, MUTED).next_to(chip.get_bottom(), UP, .12)
        kb = VGroup(*[Square(.36, color=TEAL, stroke_width=2, fill_color=TEAL, fill_opacity=.85 if b == "1" else .1) for b in "110100101101"]).arrange(RIGHT, buff=.05).move_to(RIGHT*3.5+DOWN*1.75)
        ka = arr(chip.get_bottom(), kb.get_top(), TEAL); kt = T("measured when it is needed", 28, TEAL).move_to(RIGHT*3.5+DOWN*2.55)
        ke = T("erased after use, measured again next time", 26, MUTED).move_to(RIGHT*3.5+DOWN*3.2); kb2 = kb.copy()
        self.beat("The usual way to keep a secret key is to store it in memory. | But a key that is stored in memory can be read from memory. | A device key avoids this. The chip does not store its secret. | It measures it, when it is needed, from the small errors that manufacture leaves in every chip. | After use the key can be erased, and measured again the next time.",
                  [t1, cells, m1],
                  RT(4, Succession(FadeIn(probe, run_time=.4), AnimationGroup(probe.animate(rate_func=linear).shift(RIGHT*(cells[-1].get_x()-cells[0].get_x())), LaggedStart(*[c[0].animate.set_fill(CORAL, .55) for c in cells], lag_ratio=.6), run_time=2.6), FadeIn(rd, run_time=.6))),
                  [t2, chip, cav],
                  RT(5.5, Succession(AnimationGroup(Create(zl), FadeIn(lens), FadeIn(ideal), run_time=1), AnimationGroup(Create(rough), FadeIn(zt), run_time=1.5), AnimationGroup(GrowArrow(ka), LaggedStart(*[FadeIn(b, shift=DOWN*.2) for b in kb], lag_ratio=.3), FadeIn(kt), run_time=2))),
                  RT(4, Succession(AnimationGroup(FadeOut(kb), FadeIn(ke), run_time=1), Wait(run_time=.8), LaggedStart(*[FadeIn(b, shift=DOWN*.2) for b in kb2], lag_ratio=.3, run_time=1.6))))

        # ---------------------------------------------------------------- 2
        self.sec("The proposal of 2018")
        tb = Table(a=2.5, r=.4, c=LEFT*3.7+DOWN*.35); pts = trace(-.2, -S3/2+1e-9, 1.2556, 24, .4); tr = ValueTracker(0); ry = ray(tb, pts, tr); hd = head(ry)
        wk = [k for k in range(1, len(pts)-1) if pts[k][2] == "w"]; U = [u for u, _ in birkhoff(pts)]
        dots = VGroup(*[when(Dot(tb.p(pts[k][0], pts[k][1]), radius=.065, color=CORAL), tr, ry.f[k]) for k in wk])
        nums = VGroup(*[when(T("%.4f" % u, 24).move_to([.3+1.5*(i//7), 1.45-.5*(i % 7), 0]), tr, ry.f[k]) for i, (k, u) in enumerate(zip(wk, U)) if i < 14])
        nh = T("position on the wall", 24, CORAL).move_to([1.05, 2.2, 0]); nn = T(r"arc length along the wall,\\ as a share of the perimeter", 20, MUTED).move_to([1.05, -2.45, 0])
        cp = card("Proposal of 2018", "Read the positions on the wall as numbers: a generator of random numbers.", w=3.3, color=GOLD, bs=28).move_to(RIGHT*4.95+UP*.4)
        self.play(FadeIn(tb), run_time=.5); self.add(ry, hd, dots, nums)
        self.beat("The idea began with a game of billiards. A particle moves in a hexagon with a round disc in the middle. | It flies straight, and at every wall the angle of reflection equals the angle of incidence. | Each time it hits the wall, we read its position along the wall as a number. That was our proposal of two thousand and eighteen for a generator of random numbers.",
                  None, RT(6, tr.animate(rate_func=linear).set_value(ry.f[7])), [RT(11, tr.animate(rate_func=linear).set_value(1)), quick(nh, 0, .1), quick(nn, 0, .1), quick(cp, .35, .5)])
        self.wipe(tb)
        A = trace(-.2, -S3/2+1e-9, 1.2, 26, .4); B = trace(-.2+1e-3, -S3/2+1e-9, 1.2, 26, .4); L = min(plen(A), plen(B)); A, B = cut(A, L), cut(B, L)
        tr = ValueTracker(0); rb = ray(tb, B, tr, CORAL); ra = ray(tb, A, tr, BLUE_)
        cs = card("Sinai, 1970", "Obstacles that curve outwards make the motion chaotic.", w=4.6, color=GOLD).move_to(RIGHT*3.4+UP*1.3)
        cn = card("Two paths", "The starts lie one thousandth of the side apart.", w=4.6, color=BLUE_).move_to(RIGHT*3.4+DOWN*1.3).align_to(cs, LEFT)
        self.add(rb, ra, head(rb, CORAL), head(ra, BLUE_))
        self.beat("In nineteen seventy, Sinai showed that obstacles which curve outwards make such motion chaotic. | Two paths that start almost together are soon far apart.",
                  [RT(6.5, tr.animate(rate_func=linear).set_value(ra.f[5])), quick(cs, 0, .15)], [RT(5, tr.animate(rate_func=linear).set_value(1)), quick(cn, 0, .2)])
        self.wipe(tb)
        cor = tb.p(-.5, -S3/2); las = pill("laser", CORAL, 26).move_to(cor+LEFT*1.35+DOWN*.55); lb = Line(las.get_right(), cor, color=LIME, stroke_width=4)
        C = trace(-.47, -S3/2+.05, 1.0, 14, .4); tr = ValueTracker(0); rc = ray(tb, C, tr, LIME, w=3)
        pm = pill("mirrors", GOLD, 26).move_to([-.35, 1.75, 0]); am = arr(pm.get_left(), tb.p(.75, S3/4), GOLD)
        ps = pill("scatterer", GOLD, 26).move_to([-.2, -.9, 0]); as_ = arr(ps.get_left(), tb.p(.4*math.cos(-.3), .4*math.sin(-.3)), GOLD)
        cl = card("Light does the same", "It travels in straight lines and reflects like the particle. So build the billiard on a chip.", w=4.0, color=TEAL).move_to(RIGHT*4.4+UP*.2)
        self.add(rc)
        self.beat("Light also travels in straight lines, and reflects like the particle. | So the proposal was to build the billiard on a chip: a laser, mirrors, and a scatterer in the middle.",
                  [quick(cl, 0, .2), quick(las, 0, .2), RT(5, Succession(Create(lb, run_time=.8), tr.animate(rate_func=linear, run_time=4.2).set_value(.45)))],
                  [RT(5, tr.animate(rate_func=linear).set_value(1)), quick(pm, .1, .3), quick(am, .1, .3), quick(ps, .4, .6), quick(as_, .4, .6)])

        # ---------------------------------------------------------------- 3
        self.sec("Why chaos suits a key")
        tb = Table(a=2.75, r=.76, c=LEFT*3.5+DOWN*.4)
        A = trace(-.2, -S3/2+1e-9, 1.2, 46, .76); B = trace(-.2, -S3/2+1e-9, 1.2, 46, .76*1.001); L = min(plen(A), plen(B)); A, B = cut(A, L), cut(B, L)
        tr = ValueTracker(0); rb = ray(tb, B, tr, CORAL, w=3); ra = ray(tb, A, tr, BLUE_, w=3)
        ca = card("One ray, two tables", r"blue: the disc as designed\\[3pt] red: the disc larger by one part in a thousand", w=5.0, color=GOLD).move_to(RIGHT*3.6+UP*1.7)
        cb = card("What a device key needs", "Two chips of the same design, with walls that differ by nanometres, give different answers.", w=5.0, color=TEAL).move_to(RIGHT*3.6+DOWN*.75).align_to(ca, LEFT)
        cc = T("a picture with rays; for waves see part 5", 24, MUTED).move_to(RIGHT*3.6+DOWN*2.8).align_to(ca, LEFT)
        self.play(FadeIn(tb), run_time=.5); self.add(rb, ra, head(rb, CORAL), head(ra, BLUE_))
        self.beat("Now the step from random numbers to a key. What makes the path unpredictable also makes it sensitive to the exact shape of the walls. | Here one ray starts in two tables. In the second, the disc is larger by one part in a thousand. | At first the paths agree. Then they part, and soon they have nothing in common. | A device key needs just that. Two chips of the same design, whose walls differ by nanometres, must give different answers. | This is a picture with rays. Light is a wave, and for waves the argument needs more care. Part five gives it.",
                  None, [RT(7, tr.animate(rate_func=linear).set_value(ra.f[12])), quick(ca, 0, .15)], RT(7, tr.animate(rate_func=linear).set_value(1)), cb, cc)

        # ---------------------------------------------------------------- 4
        self.sec("Never repeating?")
        tb = Table(a=2.1, r=.76, c=LEFT*4.3+DOWN*.4); tr = auto(22); ry = ray(tb, trace(.3, -S3/2+1e-9, 2.0, 90, .76), tr, w=1.8, op=.9); hd = head(ry)
        ci = card("Ideal billiard", "With exact real numbers almost every path never repeats.", w=6.6, color=TEAL).move_to(RIGHT*2.7+UP*2.0)
        h2 = T(r"\textbf{Any computer}", 30, CORAL); l1 = T(r"With $b$ bits for each coordinate a path repeats after about $1.25\times 2^{b}$ steps.", 30, w=6.6)
        l2 = T("Raw positions can be predicted: two in a row fix the whole path.", 30, w=6.6); bx = box(col(h2, l1, l2, buff=.22), CORAL).move_to(RIGHT*2.7+DOWN*.55).align_to(ci, LEFT)
        cg = pill("in the chip: light lives for about 8 reflections", GOLD, 28).move_to(RIGHT*2.7+DOWN*3.0).align_to(ci, LEFT)
        e8 = trace(-.47, -S3/2+.05, .2, 8, .76); sh = VGroup(*[Line(tb.p(a[0], a[1]), tb.p(b[0], b[1]), color=LIME, stroke_width=5, stroke_opacity=1-.1*i) for i, (a, b) in enumerate(zip(e8[:-1], e8[1:]))])
        self.play(FadeIn(tb), run_time=.5); self.add(tr, ry, hd)
        self.beat("One caution about the words never repeating. For the ideal billiard, with exact real numbers, almost every path never repeats. | In any computer, numbers have finite precision, and every computed path repeats in the end. | And the raw positions can be predicted: two of them in a row fix the whole path. So the billiard alone is not a secure generator. | The chip does not use it as a generator at all. In the cavity, light lasts for only about eight reflections.",
                  ci, [bx[0], h2, l1], l2, [quick(cg, 0, .25), FadeOut(ry, rate_func=squish_rate_func(smooth, 0, .25)), FadeOut(hd, rate_func=squish_rate_func(smooth, 0, .25)), RT(4, Create(sh, lag_ratio=1, rate_func=linear))])

        # ---------------------------------------------------------------- 5
        self.sec("How the device works")
        F = movie(); k = ValueTracker(1); cx, cy, ih = -2.35, -.3, 3.3
        bx = RoundedRectangle(corner_radius=.12, width=4.15, height=3.7, stroke_color=GOLD, stroke_width=2.5, fill_color=PANEL, fill_opacity=1).move_to([cx, cy, 0])
        im0 = fieldimg(F[1], F[0], h=ih).move_to([cx, cy, 0]); las = pill("laser", CORAL, 26).move_to([-6.2, cy, 0])
        ins = VGroup(*[VMobject(color=BLUE_, stroke_width=3).set_points_as_corners([las.get_right(), [-5.05, cy+(i-2.5)*.5, 0], [bx.get_left()[0], cy+(i-2.5)*.5, 0]]) for i in range(6)])
        rec = box(VGroup(T("10 receivers", 24), T("amplitude", 22, MUTED), T("and phase", 22, MUTED)).arrange(DOWN, buff=.13), BLUE_, buff=.18).move_to([1.75, cy, 0])
        outs = VGroup(*[Line([bx.get_right()[0], cy+(j-4.5)*.32, 0], [rec.get_left()[0], cy+(j-4.5)*.32*.25, 0], color=BLUE_, stroke_width=2.5) for j in range(10)])
        t6 = T("6 openings", 22, MUTED).move_to([-5.15, cy+1.9, 0]); tc = T(r"cavity, $60\um$ across", 24).next_to(bx, UP, .15); t10 = T("10 openings", 22, MUTED).move_to([.85, cy+2.0, 0])
        z1 = (rng.normal(size=(10, 6))+1j*rng.normal(size=(10, 6)))/math.sqrt(2); z2 = .55*z1+.85*(rng.normal(size=(10, 6))+1j*rng.normal(size=(10, 6)))/math.sqrt(2)
        HA = hgrid(z1); HB = hgrid(z2, color=CORAL); HA.move_to([4.85, cy, 0]); HB.move_to([4.85, cy, 0])
        hf = SurroundingRectangle(HA, color=MUTED, buff=.12, stroke_width=1.5); ah = arr(rec.get_right(), hf.get_left(), MUTED)
        hl = M(r"H", size=44, color=GOLD).next_to(hf, UP, .15); hn = T(r"$6\times10=60$ complex numbers", 22).next_to(hf, DOWN, .15)
        la = T(r"\textbf{chip A}", 26, GOLD).next_to(hn, DOWN, .18); lb_ = T(r"\textbf{chip B}", 26, CORAL).move_to(la)
        note = T("cavity picture: wave simulation with light in one feed; arrows drawn for illustration", 20, MUTED).move_to([-1.6, -3.55, 0])
        fl = lambda L, c: LaggedStart(*[ShowPassingFlash(l.copy().set_stroke(c, 6), time_width=.5) for l in L], lag_ratio=.12)
        self.beat("Here is the device in one picture. | A laser feeds a flat cavity, sixty micrometres across, through six openings.",
                  [las, bx, im0, tc], RT(4.5, Succession(AnimationGroup(Create(ins), FadeIn(t6), run_time=1.6), fl(ins, INK).set_run_time(2.9))))
        im = always_redraw(lambda: fieldimg(F[int(k.get_value())], F[0], h=ih).move_to([cx, cy, 0])); self.add(im); self.remove(im0)
        self.beat("Inside, the light is reflected by the walls and by the disc, and mixes. | It leaves through ten other openings, where its amplitude and phase are measured.",
                  [RT(9, k.animate(rate_func=linear).set_value(len(F)-1)), quick(note, 0, .1)], RT(4, Succession(AnimationGroup(Create(outs), FadeIn(t10), FadeIn(rec), run_time=1.6), fl(outs, INK).set_run_time(2.4))))
        im.clear_updaters()
        self.beat("Six inputs and ten outputs give a matrix of sixty complex numbers. We call it H. | A second chip of the same design has a different matrix, because its walls differ by nanometres.",
                  RT(4, [GrowArrow(ah), FadeIn(hf), FadeIn(hl), LaggedStart(*[GrowArrow(a) for a in HA], lag_ratio=.03), FadeIn(hn, rate_func=squish_rate_func(smooth, .5, 1)), FadeIn(la, rate_func=squish_rate_func(smooth, .5, 1))]),
                  RT(3, [Transform(HA, HB), Transform(la, lb_)]))

        # ---------------------------------------------------------------- 6
        self.sec("Enrolment, and the key again")
        ch = lambda names, cols: VGroup(*[pill(n, c, 26) for n, c in zip(names, cols)]).arrange(RIGHT, buff=.36)
        Lc = ch([r"measure $H$", "round", "hash", "key"], [BLUE_, GOLD, MUTED, GOLD]); Rc = ch(["measure again", "round", "hash", "same key"], [BLUE_, GOLD, MUTED, GOLD])
        Lc.move_to([0, 1.75, 0]).to_edge(LEFT, buff=.3); Rc.move_to([0, 1.75, 0]).to_edge(RIGHT, buff=.3)
        La = [arr(Lc[i].get_right(), Lc[i+1].get_left()) for i in range(3)]; Ra = [arr(Rc[i].get_right(), Rc[i+1].get_left()) for i in range(3)]
        tl = T(r"\textbf{Enrolment}, once", 28, GOLD).move_to([Lc.get_x(), 2.55, 0]); trt = T(r"\textbf{After each power-up}", 28, BLUE_).move_to([Rc.get_x(), 2.55, 0])
        dv = DashedLine([-6.8, .95, 0], [6.8, .95, 0], color=MUTED, stroke_width=1.5); li = T("inside the chip", 20, MUTED).move_to([0, 1.17, 0]).to_edge(RIGHT, buff=.3); lo = T("outside the chip", 20, MUTED).move_to([0, .72, 0]).to_edge(RIGHT, buff=.3)
        mx = (Lc.get_right()[0]+Rc.get_left()[0])/2; po = T("power off", 20, MUTED).move_to([mx, 1.75, 0])
        hp = pill("helper data: public", TEAL, 22).move_to([mx, .2, 0])
        e1 = elbow(Lc[1].get_bottom(), [Lc[1].get_x(), .2, 0], hp.get_left()); e2 = elbow(hp.get_right(), [Rc[1].get_x(), .2, 0], Rc[1].get_bottom())
        y0 = -2.45; nl = NumberLine(x_range=[0, 4, 1], length=9, color=MUTED, stroke_width=2.5, tick_size=.13).move_to([0, y0, 0]); X = lambda v: nl.n2p(v)
        tk = VGroup(*[T(str(i), 22, MUTED).next_to(X(i), DOWN, .22) for i in range(5)]); v1, v2 = 2.31, 2.44
        d1 = Dot(X(v1), radius=.09, color=GOLD); lv = T("value 2.31", 22).move_to(X(v1)+UP*1.1); ring = Circle(.2, color=GOLD, stroke_width=4).move_to(X(2))
        sn = CurvedArrow(X(v1)+UP*.12, X(2)+UP*.24, angle=1.4, color=GOLD, stroke_width=3, tip_length=.15)
        ls = T("whole number 2: the secret", 22, GOLD).move_to(X(2)+DOWN*.98)
        ob = Line(X(2)+UP*.5, X(v1)+UP*.5, color=TEAL, stroke_width=7); lo2 = T("offset 0.31: helper data", 22, TEAL).next_to(ob, LEFT, .25)
        d2 = Dot(X(v2), radius=.09, color=CORAL); l2 = T("measured again: 2.44", 22, CORAL).move_to(X(3.35)+UP*1.1); ob2 = ob.copy().set_stroke(CORAL)
        nk = T(r"\textbf{the key never leaves the chip}", 28, TEAL).move_to([3.3, -.62, 0])
        self.beat("The key is made in two steps. The first happens once, when the chip is put into service. It is called enrolment. | The chip measures its matrix, | rounds every value to a whole number, | and hashes the whole numbers into the key.",
                  [tl, dv, li, lo], [Lc[0], nl, tk, d1, lv], [La[0], Lc[1], Create(sn), FadeIn(ring), FadeIn(ls)], [La[1], Lc[2], La[2], Lc[3]])
        self.beat("It gives out only helper data. They say how far each value was from its whole number. | The helper data are public, and are stored outside the chip.",
                  [Create(ob), FadeIn(lo2)], [Create(e1), FadeIn(hp)])
        self.beat("Later, after each power up, the chip measures the matrix again. The values have moved a little. | With the helper data, every value is rounded to the same whole number as before. | So the same key returns. And the key itself never leaves the chip.",
                  [trt, po, Rc[0], FadeOut(d1), FadeOut(lv), FadeOut(sn), d2, l2],
                  RT(5, Succession(AnimationGroup(Create(e2), FadeIn(Ra[0]), FadeIn(Rc[1]), run_time=1.2), ob2.animate(run_time=1).shift(X(v2)-X(v1)), d2.animate(run_time=1.2).move_to(X(v2-.31)), d2.animate(run_time=.8).move_to(X(2)), Indicate(ring, color=GOLD, scale_factor=1.5, run_time=.8))),
                  [Ra[1], Rc[2], Ra[2], Rc[3], nk])

        # ---------------------------------------------------------------- 7
        self.sec("The design in numbers")
        tb = Table(a=2.3, r=.76, c=LEFT*4.0+DOWN*.45); tb.disc.scale(.4/.76); free = tb.path(MID, color=CORAL, w=3.5)
        fn = T("a ray that never meets the disc", 22, CORAL).move_to(LEFT*4.0+DOWN*2.85)
        def rw(i, kx, v): return VGroup(T(kx, 26, MUTED).move_to([.2, 2.0-.78*i, 0], LEFT), T(v, 28).move_to([2.0, 2.0-.78*i, 0], LEFT))
        R = [rw(0, "theorem", r"radius at least $3/4$ of the side"), rw(1, "disc", r"$r = 0.76\,a = 22.8\um$"), rw(2, "side", r"$a = 30\um$"), rw(3, "light", "940 nm"), rw(4, "film", "silicon nitride"), rw(5, "walls", "copper mirrors")]
        da = DoubleArrow(tb.p(-.5, -S3/2)+DOWN*.22, tb.p(.5, -S3/2)+DOWN*.22, color=INK, stroke_width=2.5, buff=0, tip_length=.15); ta = M("a", size=30).next_to(da, DOWN, .08)
        dr = Line(tb.p(0, 0), tb.p(.76, 0), color=LIME, stroke_width=3); tr_ = M("r", size=30, color=LIME).next_to(dr, UP, .08)
        self.beat("Now the numbers of the design. | We prove that the disc meets every ray if and only if its radius is at least three quarters of the side. | We take zero point seven six.",
                  tb, RT(7, Succession(AnimationGroup(Create(free), FadeIn(fn), run_time=2.5), AnimationGroup(tb.disc.animate.scale_to_fit_width(2*.75*tb.a), FadeIn(R[0]), run_time=3.5))),
                  [tb.disc.animate.scale_to_fit_width(2*.76*tb.a), FadeOut(free), FadeOut(fn), R[1], Create(dr), FadeIn(tr_)])
        self.beat("The side of the hexagon is thirty micrometres, and the radius of the disc twenty two point eight. | The light has a wavelength of nine hundred and forty nanometres. It travels in a film of silicon nitride, and the walls are mirrors of copper.",
                  [R[2], GrowFromCenter(da), FadeIn(ta)], RT(6, [LaggedStart(*[FadeIn(x, shift=UP*.12) for x in R[3:]], lag_ratio=.6), ShowPassingFlash(tb.poly.copy().set_fill(opacity=0).set_stroke(INK, 7), time_width=.4)]))
        self.wipe()
        s, x0 = .028, -1.5
        asm = T("assumed: walls rough by 1 nm, corners displaced by 5 nm", 28, GOLD).move_to([0, 2.65, 0])
        b1 = Rectangle(width=206*s, height=.6, stroke_width=0, fill_color=GOLD, fill_opacity=.9).move_to([x0+103*s, 1.55, 0]); k1 = T("one cavity: upper limit", 26).next_to([x0, 1.55, 0], LEFT, .3); n1 = T(r"\textbf{206} bits", 30, GOLD).next_to(b1, RIGHT, .25)
        b2 = Rectangle(width=53*s, height=.6, stroke_width=0, fill_color=TEAL, fill_opacity=.9).move_to([x0+26.5*s, .6, 0]); k2 = T("kept by a simple code", 26).next_to([x0, .6, 0], LEFT, .3); n2 = T(r"about \textbf{53} bits", 30, TEAL).next_to(b2, RIGHT, .25)
        att = T("counted against an attacker who knows the design and the statistics of the errors", 22, MUTED).move_to([0, -.3, 0])
        four = VGroup(*[Table(a=.5, r=.76, w=2.5) for _ in range(4)]).arrange(RIGHT, buff=.3).move_to([-3.1, -1.85, 0]); kp = pill("a key of 128 bits", GOLD, 30).move_to([2.6, -1.85, 0]); fa = arr(four.get_right(), kp.get_left(), GOLD)
        cnd = T("only if the errors of the four cavities are independent (the count: part 7)", 24, CORAL).move_to([0, -3.1, 0])
        self.beat("How much secret do the walls hold? | Suppose they are rough by one nanometre, and the corners are displaced by five nanometres. Both values are assumed. | Then one cavity holds at most two hundred and six secret bits. | A simple code keeps about fifty three of them. | So a key of one hundred and twenty eight bits takes four cavities, and their errors must be independent.",
                  None, asm, RT(2.5, [FadeIn(k1), GrowFromEdge(b1, LEFT), FadeIn(n1), FadeIn(att)]), RT(2, [FadeIn(k2), GrowFromEdge(b2, LEFT), FadeIn(n2)]),
                  RT(3, [LaggedStart(*[FadeIn(t, shift=UP*.15) for t in four], lag_ratio=.4), GrowArrow(fa), FadeIn(kp), FadeIn(cnd)]))

        # ---------------------------------------------------------------- 8
        self.sec("The chip, drawn and simulated")
        lay = framed("billiards_quad.png", 5.3).move_to([-3.4, -.55, 0]); sz = T(r"layout: 3.53 mm $\times$ 3.19 mm", 24).next_to(lay, UP, .12)
        cv = VGroup(*[Circle(.3, color=CORAL, stroke_width=4).move_to(at(lay, .352, fy)) for fy in (.200, .399, .601, .801)])
        hy = Rectangle(width=.2*lay[0].width, height=.47*lay[0].height, color=LIME, stroke_width=4).move_to(at(lay, .875, .40))
        p4 = pill("four cavities", CORAL, 28).move_to([2.2, 1.5, 0]); p10 = pill("ten receivers", LIME, 28).move_to([2.6, .2, 0]); p1 = pill("one laser, on a chip of its own", GOLD, 28).move_to([3.4, -1.1, 0]).align_to(p4, LEFT)
        for p in (p10,): p.align_to(p4, LEFT)
        a4 = arr(p4.get_left(), cv[0].get_right(), CORAL); a10 = arr(p10.get_left(), hy.get_right(), LIME)
        st1 = stamp("PROPOSED", 38).move_to(at(lay, .62, .82)); nph = T("a drawing from the design file, not a photograph", 26, CORAL, w=5.4).move_to([3.4, -2.6, 0]).align_to(p4, LEFT)
        self.beat("We laid out such a chip. It measures three point five three by three point one nine millimetres. | Four cavities share one laser and ten receivers. | This is a drawing from the design file, checked by software. It is not a photograph.",
                  [lay, sz], RT(3, [LaggedStart(*[Create(c) for c in cv], lag_ratio=.3), FadeIn(p4), GrowArrow(a4), Create(hy, rate_func=squish_rate_func(smooth, .4, 1)), FadeIn(p10, rate_func=squish_rate_func(smooth, .4, 1)), GrowArrow(a10, rate_func=squish_rate_func(smooth, .4, 1)), FadeIn(p1, rate_func=squish_rate_func(smooth, .7, 1))]),
                  [FadeIn(st1, scale=1.6), FadeIn(nph)])
        pk = framed("billiard_key_package.png", 5.6).move_to([3.7, -.55, 0]); st2 = stamp("PROPOSED", 44).move_to(at(pk, .5, .9))
        dies = VGroup(Rectangle(width=.37*pk[0].width, height=.32*pk[0].height, color="#2A6FDB", stroke_width=7).move_to(at(pk, .567, .425)),
                      Rectangle(width=.115*pk[0].width, height=.045*pk[0].height, color="#E0452F", stroke_width=7).move_to(at(pk, .339, .55)),
                      Rectangle(width=.31*pk[0].width, height=.125*pk[0].height, color="#0E8F7F", stroke_width=7).move_to(at(pk, .53, .66)))
        self.play(*[FadeOut(m) for m in (p4, p10, p1, a4, a10, nph, cv, hy)], FadeIn(pk), run_time=.6)
        tq = ValueTracker(0)                                              # the three dies light up one after another
        for i, d in enumerate(dies): d.add_updater(lambda m, i=i: m.set_stroke(opacity=max(0, min(1, (tq.get_value()-i/3)/.06, ((i+1)/3-tq.get_value())/.06)))); d.update()
        self.add(dies)
        self.beat("Around it we propose a package with three dies: | the photonic chip, the laser, and a control chip. | The picture says proposed, and that is meant. No such chip exists.",
                  None, RT(6, tq.animate(rate_func=linear).set_value(1)), FadeIn(st2, scale=1.6))
        self.wipe(pk, st2)
        bc = [box(T(t, 26), c, buff=.16) for t, c in (("driver in C", BLUE_), ("control chip in Verilog", TEAL), ("model of the photonic chip", GOLD))]
        st = VGroup(*bc).arrange(DOWN, buff=.42).move_to([-3.5, 1.45, 0]); sa = [arr(bc[i].get_bottom(), bc[i+1].get_top()) for i in range(2)]
        sm = T(r"\textbf{in simulation}", 26, CORAL).rotate(PI/2).next_to(st, LEFT, .3)
        r1 = pill(r"same key at $-40$ and $85\,^{\circ}$C: 27.4 ms", TEAL, 26).move_to([-3.5, -1.2, 0]); r2 = pill("another chip: rejected", CORAL, 26).move_to([-3.5, -2.1, 0]); r3 = pill("one changed bit of helper data: rejected", CORAL, 26).move_to([-3.5, -3.0, 0])
        self.beat("The control chip is written in Verilog, and its driver in C. Both run against a model of the photonic chip. | In this simulation the device makes the same key again at minus forty and at eighty five degrees Celsius, in twenty seven point four milliseconds. | It rejects another chip, and it rejects helper data with one changed bit.",
                  RT(3, [LaggedStart(*[FadeIn(b, shift=DOWN*.15) for b in bc], lag_ratio=.4), LaggedStart(*[GrowArrow(a) for a in sa], lag_ratio=.6), FadeIn(sm)]), r1, [r2, r3])

        # ---------------------------------------------------------------- 9
        self.sec("Three ways to use the chip")
        q = T("A fixed cavity with a fixed input gives a fixed output. Where does the uncertainty come from?", 28, MUTED, w=11.5).move_to(UP*2.55)
        m1 = card("Device key", r"errors of manufacture\\[3pt] needs a reading that repeats\\[3pt] \textbf{the main mode}", w=3.3, color=TEAL, bs=26)
        m2 = card("Entropy source", r"shot noise, with the signal off\\[3pt] gives random numbers\\[3pt] \textbf{the second mode}", w=3.3, color=BLUE_, bs=26)
        m3 = card("Seeded generator", r"a secret seed only\\[3pt] no advantage over software\\[3pt] \textbf{not used}", w=3.3, color=MUTED, bs=26)
        ms = VGroup(m1, m2, m3).arrange(RIGHT, buff=.4, aligned_edge=UP).move_to(UP*.55)
        i1 = VGroup(Table(a=.55, r=.76, w=2.5), Table(a=.55, r=.76, w=2.5, wall=CORAL)).arrange(RIGHT, buff=.3).move_to([m1.get_x(), -2.55, 0])
        ax = VGroup(Line(LEFT*.9, RIGHT*.9, color=MUTED, stroke_width=1.5), Line(DOWN*.9, UP*.9, color=MUTED, stroke_width=1.5)).move_to([m2.get_x(), -2.55, 0])
        cloud = VGroup(*[Dot(ax.get_center()+np.array([x, y, 0]), radius=.035, color=BLUE_) for x, y in rng.normal(0, .3, (90, 2))])
        i3 = VGroup(pill("software", MUTED, 22), Cross(stroke_color=CORAL, stroke_width=5, scale_factor=.4)).move_to([m3.get_x(), -2.55, 0])
        self.beat("A cavity with a fixed input gives a fixed output. So where does the uncertainty come from? | As a device key, the uncertainty comes from the errors of manufacture. This is the main mode. | As an entropy source, the signal is switched off, and the same receivers measure shot noise, the quantum noise of light. | A third mode, a generator run from a secret seed, has no advantage over software, and we do not use it.",
                  q, [m1, i1], [m2, FadeIn(ax), RT(5, LaggedStart(*[FadeIn(d, scale=3) for d in cloud], lag_ratio=.05))], [m3, FadeIn(i3[0]), Create(i3[1])])
        self.wipe()
        oh = T(r"\textbf{Earlier work by others}", 30, MUTED)
        ol = [T(t, 26, w=5.6) for t in ("2017, Charif: a Sinai billiard as a generator, in software", "2017, Grubel: a chaotic cavity on a chip as a device function", "2019, Di Falco: a chip with several hundred holes, for key exchange", "2015, Gao: a Sinai billiard for polaritons")]
        ob_ = box(col(oh, *ol, buff=.28), MUTED).move_to(LEFT*3.4+DOWN*.2)
        nw = card("Our claim to be first is narrow", "To our knowledge the first design of a photonic chip with guides whose cavity is a Sinai billiard in the strict sense: a polygon with one central disc, and a rule for the size of the disc.", w=5.2, color=GOLD, bs=28).move_to(RIGHT*3.6+UP*.6)
        nt = Table(a=.75, r=.76, w=3).move_to(RIGHT*3.6+DOWN*2.45)
        self.beat("What is new here, and what is not? | A generator from a Sinai billiard, in software, was published in two thousand and seventeen. Chaotic cavities on chips are not new either, and neither is a device key taken from one. | Our claim to be first is narrow. To our knowledge, this is the first design of a photonic chip whose cavity is a Sinai billiard in the strict sense: a polygon with one central disc, and a rule for the size of that disc.",
                  None, RT(5, [FadeIn(ob_[0]), FadeIn(oh), LaggedStart(*[FadeIn(x, shift=UP*.12) for x in ol], lag_ratio=.5)]), [nw, nt])

        # ---------------------------------------------------------------- 10
        self.sec("Three strict limits")
        Y = [1.8, -.45, -2.7]
        cs = [card("1. Laser and cavity agree within about 3 GHz", "Otherwise the same key does not return.", w=7.6, color=CORAL, hs=28, bs=26),
              card("2. Raw readings stay inside the chip", "The cavity is linear: its outputs for six inputs reveal it.", w=7.6, color=CORAL, hs=28, bs=26),
              card("3. No report of how well helper data fit", "A host that tries helper data of its choice would learn too much.", w=7.6, color=CORAL, hs=28, bs=26)]
        for c, y in zip(cs, Y): c.move_to([0, y, 0]).align_to([-2.4, 0, 0], LEFT)
        # 1: a laser line and the window of the cavity
        fx = Line([-6.5, Y[0]-.55, 0], [-3.1, Y[0]-.55, 0], color=MUTED, stroke_width=2); band = Rectangle(width=.5, height=1.0, stroke_width=0, fill_color=TEAL, fill_opacity=.35).move_to([-4.8, Y[0]-.05, 0])
        bt = T("3 GHz", 20, TEAL).next_to(band, UP, .08); lz = Line([-4.8, Y[0]-.55, 0], [-4.8, Y[0]+.45, 0], color=CORAL, stroke_width=5); fq = T("frequency", 18, MUTED).next_to(fx, DOWN, .08)
        # 2: a reading that does not pass the edge of the chip
        cp_ = RoundedRectangle(corner_radius=.1, width=1.9, height=1.15, stroke_color=MUTED, stroke_width=2.5, fill_color=PANEL, fill_opacity=1).move_to([-5.3, Y[1], 0]); hh = M("H", size=34, color=GOLD).move_to([-5.75, Y[1], 0])
        ha = Arrow([-5.5, Y[1], 0], [-4.4, Y[1], 0], color=CORAL, stroke_width=4, buff=0); hx = Cross(stroke_color=CORAL, stroke_width=6, scale_factor=.22).move_to([-3.85, Y[1], 0])
        # 3: a meter of the fit that the host must not see
        gc = np.array([-4.8, Y[2]-.4, 0]); ga = Arc(radius=.85, start_angle=0, angle=PI, color=MUTED, stroke_width=3).move_arc_center_to(gc); nd = Line(gc, gc+.75*np.array([math.cos(2.3), math.sin(2.3), 0]), color=CORAL, stroke_width=5)
        gt = VGroup(*[Line(gc+.72*np.array([math.cos(a), math.sin(a), 0]), gc+.85*np.array([math.cos(a), math.sin(a), 0]), color=MUTED, stroke_width=2) for a in np.linspace(0, PI, 7)])
        lid = RoundedRectangle(corner_radius=.1, width=2.1, height=1.2, stroke_color=CORAL, stroke_width=2.5, fill_color=PANEL, fill_opacity=.97).move_to(gc+UP*.38); lt = T("kept inside", 22, CORAL).move_to(lid)
        self.beat("The design has three strict limits. | One. The laser and the cavity must agree in frequency within about three gigahertz. Otherwise the key does not come back. | Two. The raw readings must stay inside the chip. The cavity is linear, so its outputs for six inputs reveal it. | Three. The chip must not tell how well helper data of the host's choice fit. A host that may try again and again would learn too much from that answer.",
                  None,
                  [quick(cs[0], 0, .15), quick(VGroup(fx, band, bt, fq), 0, .15), RT(7, Succession(FadeIn(lz, run_time=.8), Wait(run_time=1), lz.animate(run_time=1.5).move_to([-3.7, Y[0]-.05, 0]), Wait(run_time=1), lz.animate(run_time=1.5).move_to([-4.8, Y[0]-.05, 0])))],
                  [quick(cs[1], 0, .15), quick(VGroup(cp_, hh), 0, .15), RT(6, Succession(Wait(run_time=1.2), GrowArrow(ha, run_time=1.2), Create(hx, run_time=.8)))],
                  [quick(cs[2], 0, .12), quick(VGroup(ga, gt), 0, .12), RT(9, Succession(FadeIn(nd, run_time=.8), Wait(run_time=.5), Rotate(nd, -1.2, about_point=gc, run_time=1.2), Rotate(nd, .7, about_point=gc, run_time=1), Rotate(nd, -.9, about_point=gc, run_time=1), AnimationGroup(FadeIn(lid), FadeIn(lt), run_time=1)))])

        # ---------------------------------------------------------------- 11
        self.sec("Map of the film")
        def ic(n):
            if n == 1: return Table(a=.42, r=.76, w=2.5)
            if n == 2: return VGroup(Square(.8, color=MUTED, stroke_width=2), *[Dot([x, y, 0], radius=.022, color=BLUE_) for x, y in rng.uniform(-.36, .36, (40, 2))])
            if n == 3: t = Table(a=.42, r=.7, w=2.5); return VGroup(t, t.path(MID, color=TEAL, w=2.5))
            if n == 4: return VGroup(*[Square(.19, color=GOLD, stroke_width=1.5, fill_color=GOLD, fill_opacity=.9 if b == "1" else 0) for b in "10110100"]).arrange(RIGHT, buff=.04)
            if n == 5: return VGroup(Line(LEFT*.75, LEFT*.3, color=BLUE_, stroke_width=3), FunctionGraph(lambda x: .28*math.sin(14*x), x_range=[-.3, .75, .01], color=GOLD, stroke_width=3))
            if n == 6: return VGroup(Rectangle(width=1.1, height=.72, color=MUTED, stroke_width=2, fill_color=BG, fill_opacity=1), *[Table(a=.11, r=.76, w=1.5).move_to([x, y, 0]) for x in (-.28, .28) for y in (-.17, .17)])
            if n == 7: return VGroup(Line(LEFT*.75, RIGHT*.75, color=MUTED, stroke_width=2), *[Line([x, -.1, 0], [x, .1, 0], color=MUTED, stroke_width=2) for x in (-.6, -.2, .2, .6)], Dot([.07, 0, 0], radius=.07, color=GOLD))
            return VGroup(Arc(radius=.2, start_angle=0, angle=PI, color=GOLD, stroke_width=4).shift(UP*.2), RoundedRectangle(corner_radius=.06, width=.62, height=.45, stroke_color=GOLD, stroke_width=2, fill_color=GOLD, fill_opacity=.85))
        names = ["A key from chaos", "Billiards: the mathematics", "The three-quarter theorem", "Random numbers from a billiard", "From rays to light", "The photonic chip", "The key: secret bits, and the same key again", "Control chip, security, and what remains"]
        tiles = [tile(n+1, names[n], ic(n+1)).move_to([-5.1+3.4*(n % 4), 1.2-3.05*(n//4), 0]) for n in range(8)]
        veil = [Rectangle(width=3.1, height=2.6, stroke_width=0, fill_color=BG, fill_opacity=.62).move_to(t.r) for t in tiles]
        tiles[0].r.set_stroke(GOLD, 4)
        def on(i): return [FadeOut(veil[i]), tiles[i].r.animate.set_stroke(GOLD, 4), tiles[i-1].r.animate.set_stroke(MUTED, 2)]
        self.beat("Here is the map of the film. | Part two gives the mathematics of billiards. | Part three proves the three quarter theorem, and chooses the disc. | Part four asks how good the billiard is as a generator of random numbers. | Part five goes from rays to light. | Part six designs the photonic chip. | Part seven counts the key: its secret bits, and how it returns. | Part eight shows the control chip, the security, and what remains to be done.",
                  RT(2.5, LaggedStart(*[FadeIn(VGroup(t, v) if i else t, shift=UP*.12) for i, (t, v) in enumerate(zip(tiles, veil))], lag_ratio=.15)), *[on(i) for i in range(1, 8)])

        self.closing("A device key is not stored. The chip measures it from its own manufacturing errors. | The cavity is a Sinai billiard with six inputs and ten outputs, and the key is taken from its matrix of sixty complex numbers. | One cavity holds at most two hundred and six secret bits under assumed errors, a simple code keeps about fifty three, and a key of one hundred and twenty eight bits takes four cavities. | And all of this is theory and simulation. No chip has been made.",
                     "A device key is not stored: the chip measures it from its own manufacturing errors.",
                     "The cavity is a Sinai billiard: 6 inputs, 10 outputs, a matrix of 60 complex numbers.",
                     "At most 206 secret bits per cavity (assumed errors); a simple code keeps about 53; a key of 128 bits takes four cavities.",
                     "Theory and simulation: no chip has been made.")
