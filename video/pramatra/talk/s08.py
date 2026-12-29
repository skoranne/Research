from common import *
EVC = {"NODE": MUTED, "LINK": BLUE_, "HERALD": TEAL, "PHASE": GOLD, "READ": VIO, "READZ": VIO, "CLICK": CORAL, "CLICKZ": CORAL, "BIT": LIME, "SPARE": "#59D0F0"}

def events(name="p08_qpe5_iterative.tsv"):
    out = []
    for l in open(os.path.join(DATA, name)):
        if l.startswith("#") or l.startswith("cycle"): continue
        f = l.rstrip("\n").split("\t"); out.append((int(f[0]), f[2], int(f[3])))
    return out

class S08(Talk):
    num, title, sub = 8, "Control theory and the clock", "a 1 GHz state machine, heralds, feed-forward and the bitstream"

    def construct(self):
        self.opening("Part eight is about time. A photonic quantum computer is a machine that must react to detector clicks within nanoseconds, while the photons wait in delay lines. "
                     "Here is how the controller, its events, and its bitstream are designed. The clock numbers are assumptions of the model, stated as such.")

        # 1 ---------------------------------------------------------------
        self.sec("A clocked state machine")
        tk = VGroup(*[Line(UP*.2, DOWN*.2, color=MUTED, stroke_width=2).move_to([-6+i*.5, 2.2, 0]) for i in range(25)])
        tl = T(r"1 cycle = 1 ns \ (1 GHz)", 28, MUTED).next_to(tk, DOWN, .3)
        lat = VGroup(*[box(T(r"%s: \textbf{%d} cycles" % (n, c), 28, col_), col_) for n, c, col_ in (("detector", 4, CORAL), ("phase settling", 3, GOLD), ("switch", 1, BLUE_))]).arrange(RIGHT, buff=.5).move_to(DOWN*.4)
        nt = T(r"assumed latencies (R/qpuclock/clock.txt)", 24, MUTED).next_to(lat, DOWN, .35)
        self.beat("The controller is a finite-state machine on an FPGA clocked at one gigahertz, so one cycle is one nanosecond. | "
                  "Three latencies set the pace. A detector needs four cycles to report a click. A phase shifter needs three cycles to settle. And a switch needs one. | These are assumptions, not measurements, but every schedule in the film is built from them.",
                  [Create(tk), FadeIn(tl)], RT(2, *[FadeIn(b) for b in lat]), nt)
        loop = Circle(1.1, color=TEAL, stroke_width=6).move_to(LEFT*4+DOWN*2.4)
        p = Dot(loop.point_at_angle(0), .14, color=GOLD)
        dl = card("Delay loops", r"10--40 ns of fibre, or a 10 ns SiN spiral costing 1.71\% loss", 6.2, TEAL, 26, 26).move_to(RIGHT*2.2+DOWN*2.5)
        self.beat("While the controller decides, the photon cannot simply stop. | It circulates in a delay loop, ten to forty nanoseconds of fibre, or a ten nanosecond spiral on silicon nitride that costs one point seven percent of the light. | Ten nanoseconds is ten clock cycles of thinking time.",
                  [FadeOut(nt), Create(loop), FadeIn(p)], dl, MoveAlongPath(p, loop, run_time=2.5))

        # 2 ---------------------------------------------------------------
        self.sec("Events: the vocabulary of the machine")
        voc = ["NODE", "LINK", "HERALD", "PHASE", "READ", "CLICK", "BIT"]
        desc = ["a fresh photonic node enters a lane", "attempt a fusion between two lanes", "detectors say whether the fusion worked",
                "set a measurement angle", "measure in that basis", "the detector's answer", "a classical result bit"]
        rows = VGroup(*[VGroup(T(r"\texttt{%s}" % v, 28, EVC[v]), T(d, 26)).arrange(RIGHT, buff=.4) for v, d in zip(voc, desc)])
        for r in rows: r[1].next_to(r[0].get_left()+RIGHT*2.6, RIGHT, 0)
        rows.arrange(DOWN, aligned_edge=LEFT, buff=.25).move_to(DOWN*.2+LEFT*1)
        self.beat("Everything the machine does is written as a stream of events. | A NODE puts a fresh photon in a lane. | A LINK attempts a fusion between two lanes. | A HERALD is the detectors reporting whether that fusion succeeded. | "
                  "A PHASE sets a measurement angle, | a READ measures in that basis, | a CLICK is the answer, | and a BIT is a classical result. There are Z-basis versions of READ and CLICK too.",
                  None, *[FadeIn(r, shift=RIGHT*.2) for r in rows])

        # 3 ---------------------------------------------------------------
        self.sec("A real schedule: iterative phase estimation")
        ev = events(); cmax = max(c for c, _, _ in ev)
        x0, x1 = -6.2, 6.2; X = lambda c: x0+(x1-x0)*c/cmax; Y = {0: .9, 1: -.6}
        lanes = VGroup(*[Line([x0, Y[k], 0], [x1, Y[k], 0], color=PANEL, stroke_width=26) for k in (0, 1)])
        ll = VGroup(*[T("lane %d" % k, 22, MUTED).next_to([x0, Y[k]+.45, 0], RIGHT, 0) for k in (0, 1)])
        rowoff = {"NODE": .3, "LINK": .15, "HERALD": .15, "SPARE": .3, "PHASE": 0, "READ": -.15, "READZ": -.15, "CLICK": -.3, "CLICKZ": -.3, "BIT": -.3}
        ticks = VGroup(*[Line([X(c), Y[l]+rowoff[e]-.07, 0], [X(c), Y[l]+rowoff[e]+.07, 0], color=EVC[e], stroke_width=3) for c, e, l in ev])
        ax = VGroup(Line([x0, -1.5, 0], [x1, -1.5, 0], color=MUTED, stroke_width=2), *[T(str(c), 20, MUTED).move_to([X(c), -1.8, 0]) for c in (0, 100, 200, cmax)])
        axl = T(r"clock cycle", 22, MUTED).move_to([0, -2.15, 0])
        self.beat("Here is a real event trace from the simulator: iterative phase estimation on two lanes, three hundred fourteen events in three hundred forty-eight cycles. | "
                  "Each tick is one event, coloured by kind. | Read it from left to right like a musical score.",
                  [FadeIn(lanes), FadeIn(ll), Create(ax), FadeIn(axl)], RT(4, LaggedStart(*[FadeIn(t) for t in ticks], lag_ratio=.01)), None)
        zoom = card("One step, cycles 38 to 68", r"LINK, 4 cycles, HERALD; retry every 5 cycles until heralded; PHASE, 3 cycles settle, READ, 4 cycles, CLICK, BIT", 11.5, GOLD, 28, 26).move_to(DOWN*3.05)
        self.beat("Zoom into one step. The controller fires a LINK, and four cycles later the HERALD arrives. | Fusion is probabilistic, so the controller keeps trying, a new attempt every five cycles, until the link is heralded. | "
                  "Then it writes a PHASE, waits three cycles for the shifter to settle, issues a READ, and four cycles later gets the CLICK and the BIT. | Every gap you see is one of the three assumed latencies.",
                  zoom, None, None, None)

        # 3b --------------------------------------------------------------
        self.sec("Retry until heralded")
        pr = [(.5, BLUE_, "50\\% link"), (.75, TEAL, "75\\% boosted")]
        G = VGroup()
        for j, (p_, c, n) in enumerate(pr):
            v = [p_*(1-p_)**k for k in range(6)]
            b = bars(v, [str(k+1) for k in range(6)], w=4.6, h=2.4, color=c, fs=20, fmt="%.2f", vmax=.75).move_to([-3.3+6.6*j, -.6, 0])
            G.add(VGroup(b, T(r"%s: mean %.2f tries" % (n, 1/p_), 26, c).next_to(b, UP, .45)))
        xl = T(r"try on which the herald first succeeds", 24, MUTED).move_to(DOWN*2.75)
        self.beat("Because fusion is probabilistic, the number of tries is random. If each try succeeds with probability one half, | "
                  "the first success comes on try one half the time, on try two a quarter of the time, and so on. On average, two tries. | "
                  "With the Grice boost, three quarters succeed at once, and the average drops to one and a third tries. | "
                  "Across the whole regression corpus the simulator logged about three hundred eighteen thousand link tries in sequential standard mode, and one point one million in the parallel, guarded, boosted mode.",
                  xl, FadeIn(G[0]), FadeIn(G[1]), None)

        # 4 ---------------------------------------------------------------
        self.sec("Feed-forward and the Pauli frame")
        f1 = M(r"x \leftarrow s\oplus \mathrm{parity}", size=44).move_to(UP*1.2+LEFT*3.2)
        f2 = M(r"\varphi \leftarrow \pi x + p_b", size=44).move_to(UP*1.2+RIGHT*3.2)
        fl = VGroup(*[box(T(s, 28), c) for s, c in (("CLICK $s$", CORAL), ("update frame $x$", GOLD), (r"next angle $\varphi$", TEAL), ("PHASE word", BLUE_))]).arrange(RIGHT, buff=.6).move_to(DOWN*1.2)
        fa = VGroup(*[Arrow(fl[i].get_right(), fl[i+1].get_left(), buff=.05, color=MUTED) for i in range(3)])
        self.beat("Measurement-based computing has a famous wrinkle: every measurement result is random, and that randomness must be corrected later. | "
                  "PRAMATRA does not fix the photon. It keeps a Pauli frame, a classical bit x per qubit, updated with the click s and the parity of earlier results. | "
                  "That bit then flips the next measurement angle by pi, so the next PHASE word already includes the correction. | "
                  "This is feed-forward: a click turns into a new phase within a handful of cycles, which is exactly why the delay loops exist.",
                  None, f1, f2, RT(2.5, *[FadeIn(b) for b in fl], *[GrowArrow(a) for a in fa]))

        self.wipe()
        bud = VGroup(*[Rectangle(width=w*.9, height=.6, fill_color=c, fill_opacity=.9, stroke_color=BG, stroke_width=2) for w, c in ((4, CORAL), (3, GOLD))]).arrange(RIGHT, buff=0).move_to(UP*.8+LEFT*1.35)
        bl = VGroup(T("detect 4", 24, BG).move_to(bud[0]), T("settle 3", 24, BG).move_to(bud[1]))
        loop = Rectangle(width=10*.9, height=.6, stroke_color=TEAL, stroke_width=3).move_to(bud, LEFT).shift(DOWN*.9)
        ll = T(r"10 ns SiN spiral = 10 cycles", 24, TEAL).move_to(loop)
        mg = T(r"margin: 3 cycles for the controller logic and the switch", 28, MUTED).move_to(DOWN*1.6)
        self.beat("Here is the timing budget for one feed-forward step, with the assumed numbers. | The click needs four cycles to reach the controller, and the new phase needs three cycles to settle: seven in all. | "
                  "A ten nanosecond spiral holds the next photon for ten cycles. | That leaves three cycles for the logic and one switch operation. It fits, but only just, which is why the detector latency in the next section matters so much.",
                  None, [FadeIn(bud), FadeIn(bl)], [Create(loop), FadeIn(ll)], mg)

        # 5 ---------------------------------------------------------------
        self.sec("Guarded leaves: paying photons for safety")
        cs = [("direct", 5, 12, CORAL), ("guarded 50\\%", 38, 24, BLUE_), ("Grice boosted", 40, 20, TEAL)]
        pb = bars([c[1] for c in cs], [c[0] for c in cs], w=6.6, h=2.8, color=GOLD, fs=20, fmt="%d").move_to(LEFT*3.0+DOWN*.5)
        ph_ = T(r"photons per link", 28, GOLD).next_to(pb, UP, .4)
        cb = card("Why pay 8 times more", r"a direct link uses 5 photons and 12 cycles, but one lost photon kills the whole run. Guarded GHZ-3 leaves survive a loss", 4.1, CORAL, 26, 24).move_to(RIGHT*4.3+DOWN*.3)
        self.beat("Photons get lost, and the controller has to plan for it. | The cheapest link uses five photons and twelve cycles, | but if a single photon is lost the whole run is ruined. | "
                  "So PRAMATRA guards each link with GHZ-three leaves, spare entangled photons that can stand in for a lost one. A guarded fifty-percent link costs thirty-eight photons and twenty-four cycles; a Grice-boosted link costs forty photons and only twenty cycles.",
                  None, RT(2, FadeIn(pb[0]), FadeIn(ph_)), cb, RT(2, FadeIn(pb[1]), FadeIn(pb[2])))

        # 6 ---------------------------------------------------------------
        self.sec("Where the time goes")
        tb = bars([1438, 1341, 1219, 1124, 1033], ["1", "2", "4", "8", "32"], w=5, h=2.8, color=BLUE_, fs=22, fmt="%d").move_to(LEFT*3.4+DOWN*.6)
        th = T(r"Shor-15 cycles vs tiles of each kind", 26, BLUE_).next_to(tb, UP, .4)
        db = bars([389, 4078, 15896], ["1", "16", "64"], w=4, h=2.8, color=CORAL, fs=22, fmt="%d").move_to(RIGHT*3.6+DOWN*.6)
        dh = T(r"Shor-15 cycles vs detector delay", 26, CORAL).next_to(db, UP, .4)
        self.beat("Which knob speeds the machine up? Give Shor-fifteen more tiles of each kind, from one to thirty-two, | and the run only shrinks from fourteen hundred thirty-eight cycles to ten hundred thirty-three. | "
                  "Now vary the detector delay instead. At one cycle the run takes three hundred eighty-nine cycles; | at sixty-four cycles it takes almost sixteen thousand. | The detector is the clock that matters, because every herald and every feed-forward waits for it.",
                  th, FadeIn(tb), dh, FadeIn(db), None)

        # 6b --------------------------------------------------------------
        self.sec("From DAC word to light: closing the loop in FDTD")
        ax = Axes(x_range=[0, PI, PI/4], y_range=[0, 1, .5], x_length=6.4, y_length=3.6, tips=False, axis_config=dict(color=MUTED, stroke_width=2)).move_to(LEFT*2.6+DOWN*.5)
        cv = ax.plot(lambda t: math.cos(t/2)**2, color=MUTED, stroke_width=3)
        pts = [(0, .99945), (PI/4, .85288), (PI/2, .49907), (PI, 0.0)]
        dd = VGroup(*[Dot(ax.c2p(x, y), .1, color=GOLD) for x, y in pts])
        wl = VGroup(*[T(r"\texttt{%s}" % w, 20, GOLD).next_to(ax.c2p(x, 0), DOWN, .15) for w, (x, _) in zip(("0x0000", "0x2000", "0x4000", "0x8000"), pts)])
        cl = M(r"T_\mathrm{cross}=\cos^2(\varphi/2)", size=32, color=MUTED).move_to(ax.c2p(2.2, .85))
        res = card("Result", r"max $|T_\mathrm{FDTD}-\cos^2(\varphi/2)|=0.00093$; reflection $\le1.9\times10^{-4}$", 4.2, GOLD, 26, 24).move_to(RIGHT*4.4+UP*.2)
        self.beat("The last check closes the loop between the controller and the physics. Four real DAC words from the Shor event stream, zero, pi over four, pi over two, and pi, | "
                  "were written into the permittivity profile of the switch, and the switch was simulated with FDTD. | "
                  "Ideal theory says the cross-port transmission should be cosine squared of half the phase. | The four FDTD points sit on that curve, within a thousandth.",
                  RT(1.5, Create(ax), FadeIn(wl)), None, [Create(cv), FadeIn(cl)], [FadeIn(dd), FadeIn(res)])
        self.wipe()
        al = bars([794, 5887, 994, 969, 288, 9869], ["bv100", "grover5", "shor15", "qpe5", "qpe5 it.", "adder32"], w=8, h=3, color=VIO, fs=22, fmt="%d").move_to(LEFT*1.5+DOWN*.5)
        ah = T(r"cycles per program, one compiled run (1 cycle = 1 ns)", 26, VIO).next_to(al, UP, .4)
        an = card("Microseconds", r"even the 66-qubit adder runs in under 10 $\mu$s of machine time, if the assumed latencies hold", 3.6, GOLD, 26, 24).move_to(RIGHT*5.0+DOWN*.3)
        self.beat("Put together, how long do real programs take? | Bernstein-Vazirani on a hundred and one qubits needs under eight hundred cycles. Grover on five qubits needs nearly six thousand, and the thirty-two bit adder almost ten thousand. | "
                  "At one nanosecond per cycle, that is microseconds. The machine is fast in principle; what limits it is loss and the need to repeat runs, which the next parts take up.",
                  RT(2, FadeIn(ah), FadeIn(al)), None, an)

        # 6c --------------------------------------------------------------
        self.sec("Detector latency across programs")
        pg = ["bv100", "grover5", "shor15", "qpe5", "adder32"]; d1 = [274, 2125, 389, 274, 3274]; d64 = [10801, 89049, 15896, 10984, 136290]
        G = VGroup()
        for i, (n, a_, b_) in enumerate(zip(pg, d1, d64)):
            la, lb = math.log10(a_), math.log10(b_)
            r1 = Rectangle(width=.45, height=la*.55, fill_color=TEAL, fill_opacity=1, stroke_width=0); r2 = Rectangle(width=.45, height=lb*.55, fill_color=CORAL, fill_opacity=1, stroke_width=0)
            g = VGroup(r1, r2).arrange(RIGHT, buff=.08, aligned_edge=DOWN)
            G.add(VGroup(g, T(n, 22, MUTED).next_to(g, DOWN, .15), T(r"$%.0f\times$" % (b_/a_), 22).next_to(g, UP, .12)))
        G.arrange(RIGHT, buff=.6, aligned_edge=DOWN).move_to(LEFT*2.7+DOWN*.4)
        lg = VGroup(VGroup(Square(.22, fill_color=TEAL, fill_opacity=1, stroke_width=0), T("detector 1 cycle", 24)).arrange(RIGHT, buff=.15),
                    VGroup(Square(.22, fill_color=CORAL, fill_opacity=1, stroke_width=0), T("detector 64 cycles", 24)).arrange(RIGHT, buff=.15)).arrange(DOWN, aligned_edge=LEFT, buff=.2).move_to(RIGHT*4.6+UP*1.5)
        cn = card("Control lesson", r"a slow detector multiplies run time about $40\times$ for every program; fast TDCs and low-jitter detectors are a control requirement", 3.8, GOLD, 26, 24).move_to(RIGHT*4.7+DOWN*1.0)
        self.beat("The detector effect is not special to Shor. Here are five programs, each with eight tiles, at a detector delay of one cycle and of sixty-four, on a logarithmic scale. | "
                  "For every program, from Bernstein-Vazirani to the thirty-two bit adder, the slow detector costs between thirty-nine and forty-two times more cycles. | "
                  "This is a control-theory statement: the loop from click to next phase is the critical path of the whole machine, so the detector and time-to-digital converter belong in the control design, not only in the optics.",
                  [FadeIn(lg), FadeIn(G)], None, cn)

        # 7 ---------------------------------------------------------------
        self.sec("The .qpue file and the 7-stage bitstream")
        fld = [("cycle", 8, MUTED), ("phase", 8, GOLD), ("node", 4, BLUE_), ("node2", 4, BLUE_), ("step", 4, TEAL), ("lane", 2, VIO), ("lane2", 2, VIO), ("tile", 2, CORAL), ("try", 2, CORAL), ("dac", 2, LIME), ("ty", 1, GOLD), ("re", 1, TEAL)]
        R = VGroup(); x = -6.3; u = 12.6/40
        for n, b, c in fld:
            r = Rectangle(width=b*u, height=.7, fill_color=c, fill_opacity=.85, stroke_color=BG, stroke_width=2).move_to([x, 1.3, 0], LEFT)
            R.add(VGroup(r, T(n, 14 if b < 2 else (18 if b < 4 else 22), BG).move_to(r))); x += b*u
        rl = T(r"one 40-byte record: u64, f64, 3$\times$u32, 5$\times$u16, type and result bytes", 26, MUTED).next_to(R, DOWN, .35)
        sz = card("Blind Shor event files", r"$N=15$: 63194 events, 2.5 MB. \ $N=35$: 396516 events, 15.9 MB", 11, GOLD, 28, 28).move_to(DOWN*1.2)
        self.beat("The event stream is stored in a binary file with the extension q p u e. | Each event is one forty-byte record: the cycle, the phase, two nodes, the step, two lanes, the tile, the try count and the sixteen-bit DAC word. | "
                  "The blind Shor run for fifteen writes sixty-three thousand events, two and a half megabytes. For thirty-five it is almost four hundred thousand events. | "
                  "Every file was read back and checked for causality and settle-time violations, with zero found, and replayed independently.",
                  None, RT(2.5, LaggedStart(*[FadeIn(r) for r in R], lag_ratio=.15), FadeIn(rl)), sz, None)
        self.wipe()
        hdr = VGroup(*[box(T(t, 24), c, buff=.14) for t, c in ((r"\texttt{QPUEVT01}", GOLD), ("size 40", MUTED), ("lanes 11", VIO), ("events 63194", BLUE_), ("1000 MHz", TEAL), ("JSON 88 B", CORAL))]).arrange(RIGHT, buff=.2).move_to(UP*2.4)
        js = T(r"\texttt{\{N: 15, a: 7, t: 3, blind: true, gds\_sha: ccf5e6a71e8845af, fdtd\_kappa: 0.49957\}}", 22, MUTED).next_to(hdr, DOWN, .3)
        vals = [("cycle", "10587"), ("phase", r"$\pi/2$"), ("node", "2069"), ("node2", "2070"), ("step", "2915"), ("lane", "9"), ("lane2", "9"), ("tile", "2"), ("try", "3"), ("dac", "16384"), ("type", "2 = LINK"), ("result", "0")]
        rec = VGroup(*[VGroup(T(r"\texttt{%s}" % a, 24, MUTED), T(b, 26, GOLD)).arrange(DOWN, buff=.12) for a, b in vals])
        rec.arrange_in_grid(2, 6, buff=(.55, .45)).move_to(DOWN*.9)
        rk = T(r"event 18000 of the blind Shor-15 file, read from disk", 24, MUTED).next_to(rec, DOWN, .45)
        self.beat("Let us open the real file for the blind Shor-fifteen run. | The thirty-two byte header begins with the magic string Q P U E V T zero one, then the record size, eleven lanes, sixty-three thousand one hundred ninety-four events, and a one gigahertz clock. | "
                  "Then comes a short JSON note: N equals fifteen, a equals seven, a hash of the GDSII mask, and the coupler ratio measured by FDTD on that mask. | "
                  "Here is event eighteen thousand, decoded. Cycle ten thousand five hundred eighty-seven. Type two, a LINK. It joins nodes two thousand sixty-nine and two thousand seventy on lane nine through link tile two, | on the third try, with DAC word sixteen thousand three hundred eighty-four, which is a quarter of the circle: pi over two.",
                  None, FadeIn(hdr), FadeIn(js), RT(2.5, LaggedStart(*[FadeIn(r) for r in rec[:8]], lag_ratio=.1)), [FadeIn(rec[8:]), FadeIn(rk)])
        self.wipe()
        cw = card("Why stage 02 exists", r"in the blind Shor runs, an untrimmed $3\sigma$ coupler ($\Delta\kappa=-0.0062$, $p_\mathrm{err}=2.86\times10^{-4}$) starts to smear the peaks at about 32244 links", 11, CORAL, 28, 28)
        self.beat("The bitstream has a calibration stage for a concrete reason, found in the blind Shor runs. | With a coupler left untrimmed at three sigma, an error of about three in ten thousand per gate, the peaks of the output begin to smear after some thirty-two thousand links. | Deep circuits need closed-loop trimming before they run, and error correction once loss is switched on.",
                  None, cw, None)
        self.wipe()
        sg = ["01 self-test", "02 calibration", "03 error control", "04 checkpoint", "05 splicing", "06 execution", "07 readout EC"]
        P = VGroup(*[box(T(s, 24), PAL[i], buff=.16) for i, s in enumerate(sg)]).arrange(DOWN, buff=.16).move_to(LEFT*3.3+DOWN*.2)
        pc = card("Stage 07", r"invert the detector confusion matrix, then continued fractions recover the period and the factors", 5.4, LIME, 28, 26).move_to(RIGHT*3.4+DOWN*.2)
        self.beat("Finally, the program is wrapped in a seven-stage bitstream, like a boot sequence. | Self-test, calibration of the trims, error control, a checkpoint, splicing of reusable components, | the execution itself, | "
                  "and stage seven: readout error correction, which undoes known detector errors and, for Shor, runs the continued-fraction step that turns a measured phase into a period and a factor.",
                  None, RT(2.5, *[FadeIn(p) for p in P[:5]]), FadeIn(P[5]), [FadeIn(P[6]), FadeIn(pc)])

        self.closing("To remember from part eight. | The controller is a one gigahertz state machine with assumed latencies of four, three and one cycles. | "
                     "Everything is an event: links are retried until a herald succeeds, and feed-forward corrects the next angle through a Pauli frame. | "
                     "Detector delay, not tile count, sets the run time. | And the event stream is a forty-byte-per-event file, checked and replayed, inside a seven-stage bitstream.",
                     r"1 GHz FSM; detector 4, settle 3, switch 1 cycles (assumed)",
                     r"LINK$\to$HERALD retries; Pauli frame $\varphi\leftarrow\pi x+p_b$",
                     r"Shor-15: 32 tiles saves 28\%; detector delay 1$\to$64 costs $40\times$",
                     r"\texttt{.qpue}: 40 B/event, 0 violations; 7-stage bitstream")
