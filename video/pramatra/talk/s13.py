from common import *
import csv

def tbl(rows, fs=24, buff=(.5, .2), hc=GOLD):
    cells = [[T(c, fs, hc if i == 0 else INK) for c in r] for i, r in enumerate(rows)]
    g = VGroup(*[c for r in cells for c in r]).arrange_in_grid(len(rows), len(rows[0]), buff=buff, col_alignments="l"*len(rows[0]))
    y = (cells[0][0].get_bottom()[1]+cells[1][0].get_top()[1])/2
    g.add(Line([g.get_left()[0], y, 0], [g.get_right()[0], y, 0], color=MUTED, stroke_width=1.5))
    return g

def axes(xr, yr, xl=6, yl=3.2, xt=(), yt=(), xlab="", ylab="", fs=20):
    a = Axes(x_range=xr, y_range=yr, x_length=xl, y_length=yl, tips=False, axis_config=dict(color=MUTED, stroke_width=2))
    g = VGroup(a)
    for v, s in xt: g.add(T(s, fs, MUTED).next_to(a.c2p(v, yr[0]), DOWN, .12))
    for v, s in yt: g.add(T(s, fs, MUTED).next_to(a.c2p(xr[0], v), LEFT, .12))
    if xlab: g.add(T(xlab, fs, MUTED).next_to(a.x_axis, DOWN, .5))
    if ylab: g.add(T(ylab, fs, MUTED).rotate(PI/2).next_to(a.y_axis, LEFT, .55))
    g.ax = a; return g

def mzi(sw=4, L=5.0, gap=.9, color=BLUE_):
    """2x2 Mach-Zehnder switch: two guides, two couplers, a heater on the top arm"""
    up, dn = gap/2, -gap/2
    def guide(y0, y1):
        return VMobject(color=color, stroke_width=sw).set_points_smoothly([
            [-L/2, y0, 0], [-L/2+.6, y0, 0], [-L/4, y0*.25, 0], [-L/8, y0, 0], [L/8, y0, 0], [L/4, y0*.25, 0], [L/2-.6, y1, 0], [L/2, y1, 0]])
    a, b = guide(up, up), guide(dn, dn)
    h = Rectangle(width=L/4, height=.16, fill_color=CORAL, fill_opacity=1, stroke_width=0).move_to([0, up+.2, 0])
    c1 = DashedVMobject(Ellipse(.9, .7, color=MUTED, stroke_width=1.5)).move_to([-L/4, 0, 0])
    c2 = DashedVMobject(Ellipse(.9, .7, color=MUTED, stroke_width=1.5)).move_to([L/4, 0, 0])
    g = VGroup(a, b, h, c1, c2); g.top, g.bot, g.heater = a, b, h; return g

FANO = [(0, 1, 3), (1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 0), (5, 6, 1), (6, 0, 2)]

class S13(Talk):
    num, title, sub = 13, "Optical circuit switches", "MZI switches, projective planes, Palomar, BF16"
    def construct(self):
        self.opening("Part thirteen is about the optical circuit switch, the O C S. | It is the piece of glass that decides which chip talks to which chip, and when. "
                     "Everything in this part, like everything in the film, is a simulation: field solves, traffic models, and generated layout. Nothing here has been fabricated.")

        # ---------------- 1. why ----------------
        self.sec("Why a QPU needs a switch")
        a = chip().scale(.55).move_to(LEFT*4.2+UP*.3); b = chip().scale(.55).move_to(RIGHT*4.2+UP*.3)
        la, lb = T("chip A", 24, MUTED).next_to(a, DOWN, .3), T("chip B", 24, MUTED).next_to(b, DOWN, .3)
        fib = VGroup(*[Line(a.get_right()+RIGHT*.15+UP*(.6-.4*i), b.get_left()+LEFT*.15+UP*(.6-.4*i), color=MUTED, stroke_width=2) for i in range(4)])
        sw = box(T(r"\textbf{OCS}", 30, GOLD), GOLD).move_to(UP*.3)
        self.beat("A single four by four chip holds sixteen qubit sites, each a photon circulating in a delay loop. | That is enough for one small logical qubit and no more. "
                  "To grow, we must connect chips, | and the connection is light in fibre.", [FadeIn(a), FadeIn(la)], [FadeIn(b), FadeIn(lb)], Create(fib))
        c = card("The switch's job", r"Route a photon from any site on one chip to any site on another, in nanoseconds, and lose almost nothing on the way.", 9.5, GOLD).to_edge(DOWN, buff=.4)
        self.beat("A fixed fibre bundle only joins fixed pairs of sites. | An optical circuit switch sits in the middle and re-wires the bundle on demand, | "
                  "so that any lane can meet any other lane. Its job is simple to say and hard to do: route the photon, and lose almost nothing.", None, FadeIn(sw), c)
        self.beat("Every tenth of a decibel the switch costs is paid again on every seam between chips, | and part fourteen will show that seams are where error correction lives or dies. "
                  "So the first question is: what is one switch element, and how good is it?", Indicate(sw, color=CORAL), None)

        # ---------------- 2. the MZI ----------------
        self.sec("One element: the 2x2 Mach-Zehnder switch")
        m = mzi().move_to(UP*1.2)
        ins = VGroup(T("in 1", 22, MUTED).next_to(m.top, LEFT, .15), T("in 2", 22, MUTED).next_to(m.bot, LEFT, .15))
        outs = VGroup(T("bar", 22, MUTED).next_to(m.top, RIGHT, .15), T("cross", 22, MUTED).next_to(m.bot, RIGHT, .15))
        ph = M(r"\varphi", size=34, color=CORAL).next_to(m.heater, UP, .12)
        self.beat("The element is a Mach Zehnder interferometer. | Two waveguides come close twice; each close approach is a fifty fifty coupler. | "
                  "Between them, a heater or an electro optic section adds a phase phi to one arm.", Create(m[:2]), [FadeIn(m[3:]), FadeIn(ins), FadeIn(outs)], [FadeIn(m.heater), FadeIn(ph)])
        p1 = Dot(color=GOLD, radius=.1).move_to(m.top.get_start())
        self.beat("A photon entering the top guide is split by the first coupler into both arms. | "
                  "At the second coupler the two halves interfere, | and the phase decides where it leaves.", FadeIn(p1), MoveAlongPath(p1, m.top, run_time=2), MoveAlongPath(p1.copy(), m.bot, run_time=1))
        eq = M(r"T_{\rm cross}=\cos^2(\varphi/2),\qquad T_{\rm bar}=\sin^2(\varphi/2)", size=36).move_to(DOWN*.4)
        self.beat("With the phase at zero the light crosses over; with the phase at pi it stays in the bar guide. | In between, the split follows cosine squared of half the phase.", FadeOut(p1), eq)
        rows = list(csv.DictReader(open(os.path.join(DATA, "p13_optical_multiplier.csv"))))
        A = axes([0, 3.3, 1], [0, 1.05, .25], 5.2, 2.3, xt=[(0, "0"), (math.pi/2, r"$\pi/2$"), (math.pi, r"$\pi$")], yt=[(0, "0"), (.5, "0.5"), (1, "1")],
                 xlab=r"phase $\varphi$ (rad)").move_to(LEFT*3.3+DOWN*2.35)
        cur = A.ax.plot(lambda x: math.cos(x/2)**2, [0, 3.3], color=MUTED, stroke_width=2)
        dots = VGroup(*[Dot(A.ax.c2p(float(r["phi_rad"]), float(r["T_cross_fdtd"])), color=GOLD, radius=.07) for r in rows])
        dots2 = VGroup(*[Dot(A.ax.c2p(float(r["phi_rad"]), float(r["T_bar_fdtd"])), color=TEAL, radius=.07) for r in rows])
        self.play(eq.animate.scale(.8).move_to(UP*-.35+RIGHT*0), run_time=.5)
        self.beat("Here are the field solver's numbers for the switch, the gold dots for cross and the teal dots for bar, | against the ideal curve. "
                  "The largest error over the sweep is about one part in a thousand.", [FadeIn(A), Create(cur)], [FadeIn(dots), FadeIn(dots2)])
        t = tbl([["2x2 TFLN MZI, 1550 nm", "insertion loss", "crosstalk"], ["cross state", "0.005 dB", r"$-61.5$ dB"], ["bar state", "0.014 dB", r"$-57.2$ dB"]], 24).move_to(RIGHT*3.6+DOWN*2.3)
        self.beat("The full table from the 2 D compact fourth order F D T D of a thin film lithium niobate switch at fifteen fifty nanometres: | "
                  "in the cross state, five thousandths of a decibel of loss and minus sixty one and a half decibels of crosstalk; | "
                  "in the bar state, fourteen thousandths of a decibel and minus fifty seven. These are single element numbers in an ideal simulated geometry; real fabrication will be worse.",
                  FadeIn(t[-1]), [FadeIn(m_) for m_ in t[:6]], [FadeIn(m_) for m_ in t[6:9]])

        # ---------------- 2b. Benes ----------------
        self.sec("From one switch to a fabric: the Benes network")
        xs = [-4.8, -2.4, 0, 2.4, 4.8]; ys = [1.65, .55, -.55, -1.65]
        sws = VGroup(*[Square(.62, stroke_color=BLUE_, stroke_width=2.5, fill_color=PANEL, fill_opacity=1).move_to([x, y-.25, 0]) for x in xs for y in ys])
        def port(st, p, side): return np.array([xs[st]+side*.31, ys[p//2]-.25+(.15 if p % 2 == 0 else -.15), 0])
        def shuf(p, st): return ((p << 1) | (p >> 2)) & 7 if st < 2 else ((p >> 1) | ((p & 1) << 2))
        wires = VGroup(*[Line(port(st, p, 1), port(st+1, shuf(p, st), -1), color=MUTED, stroke_width=1.6) for st in range(4) for p in range(8)])
        self.beat("One two by two switch is not a fabric. | Wire many of them in stages and you get a Benes network: | eight inputs, eight outputs, five stages of four switches each, "
                  "and it can realise every one of the forty thousand three hundred twenty permutations of its ports.", None, FadeIn(sws, lag_ratio=.05), Create(wires))
        p, path = 3, []
        for st in range(4):
            q = shuf(p, st); path.append(Line(port(st, p, 1), port(st+1, q, -1), color=GOLD, stroke_width=5)); p = q
        ph = Dot(color=GOLD, radius=.1).move_to(port(0, 3, -1))
        self.beat("A photon entering port three meets one switch per stage. | Each switch is set to bar or cross by its phase, and the path threads through.",
                  FadeIn(ph), [Create(VGroup(*path), run_time=2), ph.animate(run_time=2).move_to(port(4, p, 1))])
        st = M(r"2\log_2 N-1\ 	ext{stages}", size=34).to_edge(DOWN, buff=.9)
        il = T(r"per MZI: 0.025 dB real (3$\sigma$), 0.045--0.055 dB pessimistic; plus 0.51 dB for two trident facets", 24, CORAL).to_edge(DOWN, buff=.35)
        self.beat("An N port Benes network needs two log two N minus one stages, so loss grows only with the logarithm of the size. | "
                  "For the scale out study, each switch element is booked at twenty five thousandths of a decibel, three sigma, or up to fifty five thousandths pessimistically, "
                  "and every path also pays half a decibel for the two trident fibre facets. Those three numbers drive all the loss columns in part fourteen.", st, il)

        # ---------------- 3. projective planes ----------------
        self.sec("Who connects to whom: projective planes")
        R = 2.2; c0 = LEFT*3.3+DOWN*.3
        P = ring(7, R, c0)
        pts = VGroup(*[Dot(P[i], radius=.16, color=GOLD) for i in range(7)])
        nums = VGroup(*[T(str(i), 24, MUTED).move_to(c0+(R+.45)*(P[i]-c0)/R) for i in range(7)])
        self.beat("Now the wiring plan. Suppose we have seven chips. | We want every pair of chips to share a switch, | and every switch to serve the same number of chips. That is exactly a projective plane.",
                  None, [FadeIn(pts), FadeIn(nums)], None)
        tri = [Polygon(*[P[i] for i in L], color=PAL[k], stroke_width=3, fill_opacity=.08) for k, L in enumerate(FANO)]
        rc = side(card("Fano plane PG(2,2)", r"7 points (chips), 7 lines (switch hubs). Each line holds 3 points; each pair of points lies on exactly one line.", 5.6, GOLD), x=.6, y=2.4)
        self.beat("This is the Fano plane, the projective plane over the field with two elements. | Seven points are the chips. | Seven lines are the switch hubs, drawn as triangles. "
                  "Each hub joins three chips, and any two chips meet on exactly one hub.", rc, RT(2, *[Create(x) for x in tri[:3]]), RT(2, *[Create(x) for x in tri[3:]]))
        ds = M(r"L_k=\{k,\;k+1,\;k+3\}\bmod 7", size=36).next_to(rc, DOWN, .5).align_to(rc, LEFT)
        self.beat("There is a beautiful shortcut. | Every line is the set k, k plus one, k plus three, modulo seven. "
                  "So the plane is a ring Z seven, and one difference set generates all the wiring.", None, ds)
        gen = M(r"|PG(2,q)|=q^2+q+1", r"\\ q+1\ \text{points per line}", size=32).next_to(ds, DOWN, .5).align_to(rc, LEFT)
        self.beat("The same construction works over any finite field G F of q. | The plane has q squared plus q plus one points, and every line has q plus one of them. "
                  "For q equals five, that is thirty one chips on hubs of radix six, the Palomar base. For q equals nine, ninety one chips.", None, gen)

        # ---------------- 4. torus vs DK ----------------
        self.sec("Torus and Dhillon-Karmarkar layouts")
        D = [0, 1, 4, 14, 16]
        P21 = ring(21, 2.4, LEFT*3.3+DOWN*.35)
        d21 = VGroup(*[Dot(P21[i], radius=.1, color=GOLD) for i in range(21)])
        L0 = VGroup(*[Line(P21[D[i]], P21[D[j]], color=CORAL, stroke_width=2) for i in range(5) for j in range(i+1, 5)])
        cap = side(card("PG(2,4): 21 points", r"one line $=\{0,1,4,14,16\}$ mod 21; its 20 differences are all different, so the shifts give every line.", 5.6, CORAL), x=.6, y=2.4)
        self.beat("Take q equals four: twenty one points. | One line is the set zero, one, four, fourteen, sixteen. "
                  "Its twenty pairwise differences are all distinct, | so shifting it around the ring gives all twenty one lines.", FadeIn(d21), cap, Create(L0))
        grid = {i: np.array([-5.5+(i % 7)*0.9, .7-(i % 3)*1.1, 0])+DOWN*.6 for i in range(21)}
        crt = M(r"\Z_{21}\cong\Z_3\times\Z_7", r"\\ x\mapsto(x\bmod 3,\;x\bmod 7)", size=30).next_to(cap, DOWN, .5).align_to(cap, LEFT)
        self.beat("A ring is a poor floor plan for a rack. | The Chinese remainder theorem splits Z twenty one into Z three times Z seven, | "
                  "so each point moves to a place on a three by seven torus, and the hub lines become short regular wraps.",
                  FadeOut(L0), crt, RT(2.5, *[d21[i].animate.move_to(np.array([-5.7+(i % 7)*.8, 1.3-(i % 3)*1.0, 0])) for i in range(21)]))
        hub = [d21[i] for i in D]
        self.beat("Watch the hub we drew a moment ago. | Its five chips light up on the torus. "
                  "Every other hub is the same picture, shifted by one step along both directions of the torus at once, so twenty one hubs are wired from a single pattern, and a rack can be cabled by rule rather than by table.", None, RT(1.5, *[x.animate.set_color(CORAL).scale(1.6) for x in hub]))
        dk = card("Dhillon-Karmarkar", r"the same incidence, laid out by CRT on a torus: PG(2,4) on $\Z_3\times\Z_7$, PG(2,9) on $\Z_7\times\Z_{13}$, PG(2,5) stays a ring $\Z_{31}$.", 11.5, TEAL, bs=26).to_edge(DOWN, buff=.3)
        self.beat("This is the Dhillon Karmarkar layout used on the studio website. | The same rule puts the ninety one points of P G two nine on a seven by thirteen torus. "
                  "Thirty one is prime, so the Palomar base stays a single ring.", None, dk)

        # ---------------- 5. Palomar fabric ----------------
        self.sec("Palomar: a 136-port fabric from PG(2,5)")
        v = [2.22, 2.62, 2.77, 2.79, 2.0]
        B = bars(v, ["min", "mean", "p99", "max", "MEMS ref"], w=6.5, h=3.2, color=BLUE_, fs=24, vmax=3.0).move_to(LEFT*3+DOWN*.4)
        B[-1][0].set_fill(MUTED)
        self.beat("The Palomar fabric builds a one hundred thirty six by one hundred thirty six switch out of P G two five, times five. | "
                  "Across every path through it, simulated insertion loss runs from two point two two decibels at best, | two point six two on average, "
                  "two point seven seven at the ninety ninth percentile and two point seven nine at worst.", None, [FadeIn(B[0]), FadeIn(B[1])], [FadeIn(B[2]), FadeIn(B[3])])
        k = side(card("Honest comparison", r"a commercial MEMS switch is quoted at 2.0 dB; Palomar is \textbf{0.2 to 0.8 dB worse}. Worst crosstalk $-47.8$ dB.", 5.4, CORAL), x=.9, y=2.2)
        self.beat("For comparison, a commercial MEMS switch is quoted at two decibels. | So the photonic fabric is not better on loss; it is a fraction of a decibel worse. "
                  "What it buys is speed: it switches in nanoseconds instead of milliseconds. Worst crosstalk is minus forty seven point eight decibels.", FadeIn(B[4]), k)
        k2 = card("Classical link check", r"PG(2,9), 400G-FR4 PAM4: switch IL 0.515 dB, margin $+4.87$ dB, post-FEC BER 0.", 5.4, LIME).next_to(k, DOWN, .4).align_to(k, LEFT)
        self.beat("The same switch also carries ordinary data. | A four hundred gigabit F R four link through a P G two nine hub loses half a decibel in the switch, "
                  "keeps four point eight seven decibels of margin, and shows zero errors after forward error correction in the link simulation.", None, k2)

        # ---------------- 6. queues ----------------
        self.sec("Waiting at the switch: heralded versus distilled")
        A2 = axes([0, 200, 50], [0, 1, .5], 7, 2.6, xt=[(0, "0"), (100, "100 ns"), (200, "200")], xlab="time a seam photon waits in the OCS queue").move_to(LEFT*2.2+DOWN*1.1)
        g1 = A2.ax.plot(lambda x: math.exp(-((x-28.3)/5)**2/2), [0, 200], color=TEAL)
        g2 = A2.ax.plot(lambda x: .55*math.exp(-((x-117.8)/22)**2/2), [0, 200], color=CORAL)
        lim = DashedLine(A2.ax.c2p(100, 0), A2.ax.c2p(100, 1), color=GOLD)
        self.beat("A switch is shared, so photons queue for it. | The cycle accurate model of the Palomar fabric, serving a distance eleven surface code on sixteen chips, "
                  "gives heralded seam photons a mean wait of twenty eight point three nanoseconds.", FadeIn(A2), Create(g1))
        l1 = T(r"heralded: mean 28.3 ns", 24, TEAL).move_to(RIGHT*4.3+UP*1.4); l2 = T(r"distilled: mean 117.8 ns", 24, CORAL).next_to(l1, DOWN, .3).align_to(l1, LEFT)
        l3 = T(r"87\% of distilled waits $>$ 100 ns", 24, GOLD).next_to(l2, DOWN, .3).align_to(l1, LEFT)
        self.beat("Shown are schematic shapes, placed at the simulated means. | Distilled seams, which spend two raw pairs to make one better pair, wait much longer: "
                  "a mean of one hundred seventeen point eight nanoseconds, | and eighty seven percent of their waits exceed one hundred nanoseconds. "
                  "A photon waiting in a delay line is a photon slowly being lost, so better seams cost time, and time costs loss.", FadeIn(l1), [Create(g2), FadeIn(l2)], [Create(lim), FadeIn(l3)])

        self.beat("So the switch design is a trade between three things: | loss per element, the number of stages a photon crosses, and the time it waits for its turn. "
                  "Part fourteen will show what each of them does to a code spread over many chips.", None, None)

        # ---------------- 7. BF16 and LLM ----------------
        self.sec("Beyond qubits: BF16 OCS and an LLM pool")
        w1 = waveguides(4, 6, .5).move_to(LEFT*3.2+UP*1.2)
        bits = VGroup(*[Square(.32, stroke_color=MUTED, fill_color=[GOLD, BLUE_, TEAL][0 if i < 1 else 1 if i < 9 else 2], fill_opacity=.9) for i in range(16)]).arrange(RIGHT, buff=.04).move_to(LEFT*3.2+DOWN*.2)
        bl = T(r"sign $|$ 8 exponent $|$ 7 mantissa", 22, MUTED).next_to(bits, DOWN, .2)
        self.beat("The same switching fabric was also studied as a classical accelerator interconnect. | "
                  "A bfloat sixteen number has one sign bit, eight exponent bits, and seven mantissa bits, | and each is carried as photons, protected by a SECDED twenty two sixteen code.",
                  Create(w1), [FadeIn(bits), FadeIn(bl)], None)
        g = side(card("BF16 OCS", r"112,560-gate GDSII and netlist generated; SECDED(22,16) encode and decode traces in simulation.", 5.4, BLUE_),
                 card("LLM pool, 91 engines", r"9100/9100 tokens, 0 collisions, 42,563 tok/s; weights 390.2 GB $\to$ 81.9 GB (4.76$\times$).", 5.4, VIO), x=.9, y=2.3)
        flow = VGroup(*[Dot(w1[i].get_start(), radius=.08, color=GOLD) for i in range(4)])
        self.play(*[MoveAlongPath(flow[i], w1[i], run_time=1.6, rate_func=linear) for i in range(4)]); self.remove(flow)
        self.beat("A generator builds a one hundred twelve thousand five hundred sixty gate layout for it. | "
                  "And a traffic model of a language model pool on ninety one engines, wired as P G two nine, delivers all nine thousand one hundred tokens with no collisions, "
                  "at about forty two and a half thousand tokens per second, and shrinks weight memory from three hundred ninety to eighty two gigabytes.", g[0], g[1])
        n = T(r"\textbf{traffic simulation, not a hardware run}", 28, CORAL).to_edge(DOWN, buff=.5)
        self.beat("Let me be blunt about that last line: it is a traffic simulation, not a measurement on hardware. | It shows the wiring plan is free of collisions, nothing more.", n, Indicate(n, color=CORAL))

        self.closing("To remember from part thirteen. | One Mach Zehnder switch, simulated, loses five to fourteen thousandths of a decibel. | "
                     "Projective planes give a wiring where every pair of chips shares exactly one hub, laid out on a torus by the Chinese remainder theorem. | "
                     "The Palomar fabric loses about two point six decibels, slightly worse than MEMS, but it switches in nanoseconds. | "
                     "And better seams make photons wait: heralded twenty eight nanoseconds, distilled one hundred eighteen.",
                     r"MZI element: IL 0.005--0.014 dB, XT below $-57$ dB (FDTD).",
                     r"PG(2,q): $q^2+q+1$ chips, each pair on exactly one hub; CRT torus layout.",
                     r"Palomar 136x136: mean IL 2.62 dB vs 2.0 dB MEMS, but ns switching.",
                     r"Queues: heralded 28.3 ns, distilled 117.8 ns (87\% over 100 ns).")
