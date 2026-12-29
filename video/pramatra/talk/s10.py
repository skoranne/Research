from common import *

def hist(counts, w=5.6, h=2.6, color=BLUE_, fs=20, labels=None):
    tot = sum(counts) or 1; p = [c/tot for c in counts]
    g = bars([100*x for x in p], labels or [str(i) for i in range(len(p))], w=w, h=h, color=color, fs=fs, fmt="%.0f", vmax=100*max(max(p), 1e-9))
    return g
def lineplot(ax, xs, ys, c, dots=True):
    pts = [ax.c2p(x, y) for x, y in zip(xs, ys)]
    l = VMobject(stroke_color=c, stroke_width=4).set_points_as_corners(pts)
    return VGroup(l, *[Dot(p, .07, color=c) for p in pts]) if dots else l

class S10(Talk):
    num, title, sub = 10, "Shor's algorithm on PRAMATRA", "15, 21, 33 and 35: what the runs show, and what they do not"
    def construct(self):
        self.opening("Part ten. Shor's algorithm is the program everyone asks about. It is also the one most often oversold. "
                     "In this part we run it on the simulated PRAMATRA chip for fifteen, twenty one, thirty three and thirty five, "
                     "and we are careful, at every step, about what each run actually proves.")

        # ---------------- 1
        self.sec("Factoring is finding a period")
        seq = [1, 7, 4, 13, 1, 7, 4, 13]
        cells = VGroup(*[box(M(str(v), size=40), PAL[i % 4], buff=.2) for i, v in enumerate(seq)]).arrange(RIGHT, buff=.25).move_to(UP*.9)
        exps = VGroup(*[M("7^{%d}" % i, size=30, color=MUTED).next_to(cells[i], UP, .25) for i in range(8)])
        hdr = M(r"f(x) = 7^x \bmod 15", size=44).move_to(UP*2.7)
        br = Brace(cells[:4], DOWN, color=GOLD); rl = M("r = 4", size=40, color=GOLD).next_to(br, DOWN, .2)
        self.beat("Start with the arithmetic, which needs no quantum mechanics at all. | Pick a number to factor, fifteen, and a base that shares no factor with it, seven. "
                  "| Now take powers of seven, and keep only the remainder after dividing by fifteen. | One, seven, four, thirteen, | and then one again. The sequence repeats. "
                  "| The length of the repeat is called the period, or order. Here r is four.",
                  None, Write(hdr), FadeIn(exps), LaggedStart(*[FadeIn(c, shift=UP*.2) for c in cells[:4]], lag_ratio=.3),
                  LaggedStart(*[FadeIn(c, shift=UP*.2) for c in cells[4:]], lag_ratio=.2), [GrowFromCenter(br), FadeIn(rl)])
        g1 = M(r"7^{r/2} = 49,\quad \gcd(49-1,\,15) = 3,\quad \gcd(49+1,\,15) = 5", size=38, color=TEAL).move_to(DOWN*2.4)
        self.beat("Why does the period help? Because seven to the power two, minus one, times seven to the power two, plus one, is a multiple of fifteen. "
                  "| So the greatest common divisor of forty eight and fifteen gives three, and of fifty and fifteen gives five. Fifteen is three times five. "
                  "Finding a gcd is easy for any computer. Finding the period is the hard part, and that is the only job of the quantum circuit.", None, Write(g1))
        self.wipe()
        reg = VGroup(*[box(T(s, 26), c, buff=.22) for s, c in [(r"control register\\$t$ qubits", BLUE_), (r"controlled $a^{2^k} \bmod N$\\modular exponentiation", CORAL),
                                                                (r"inverse QFT", VIO), (r"read $y$", GOLD), (r"continued fraction\\$y/2^t \approx s/r$", TEAL)]]).arrange(RIGHT, buff=.4).move_to(UP*.6)
        ar = VGroup(*[Arrow(reg[i].get_right(), reg[i+1].get_left(), buff=.05, color=MUTED) for i in range(4)])
        nt = T(r"the costly part is the modular exponentiation: thousands of gates for even tiny $N$", 28, MUTED).move_to(DOWN*2.2)
        self.beat("The quantum part has the same shape for every N. | A control register is put into superposition. | It drives a modular exponentiation on a work register, "
                  "| an inverse quantum Fourier transform turns the period into peaks, | the register is read, giving a number y, | and a classical continued fraction "
                  "turns y over two to the t into a guess for s over r. | Almost all the cost is the modular exponentiation in the middle.",
                  None, FadeIn(reg[0]), [Create(ar[0]), FadeIn(reg[1])], [Create(ar[1]), FadeIn(reg[2])], [Create(ar[2]), FadeIn(reg[3])], [Create(ar[3]), FadeIn(reg[4])], FadeIn(nt))

        # ---------------- 2
        self.sec("Two kinds of Shor circuit")
        c1 = card("Compiled demonstrator", r"\texttt{shor15.qasm}, \texttt{shor21.qasm}: modular exponentiation written over the known cycle (Smolin, Smith and Vargo 2013). The circuit already encodes the answer.", w=5.6, color=CORAL, hs=28, bs=26)
        c2 = card("Blind circuit", r"Beauregard construction: generic adders and multipliers for $a^x \bmod N$, built without using the factors. Thousands of operations.", w=5.6, color=TEAL, hs=28, bs=26)
        VGroup(c1, c2).arrange(RIGHT, buff=.5, aligned_edge=UP).move_to(UP*.4)
        w = T(r"A compiled demonstrator shows the machine \emph{runs} such programs, not that it \emph{factors}.", 30, GOLD).move_to(DOWN*2.6)
        self.beat("There are two very different ways to write that middle block, and the difference is the whole honesty question. | "
                  "The first is the compiled demonstrator. Almost every published Shor experiment does this: since we already know the period of seven mod fifteen, "
                  "we only build the few gates that cycle through one, seven, four, thirteen. It is small, but it already encodes the answer. "
                  "| The second is a blind circuit, following Beauregard: real adders and multipliers that compute a to the x mod N for any input, "
                  "built without knowing the factors. It is honest, and it is enormous. | So a compiled demonstrator shows that the machine runs such a program. It does not show that it factors.",
                  None, FadeIn(c1), FadeIn(c2), FadeIn(w))

        # ---------------- 3
        self.sec("Shor-15 through the compiler")
        f = VGroup(*[bars([a, b], ["before", "after"], w=2.6, h=2.6, color=c, fs=22, fmt="%d") for (a, b), c in [((44, 5), CORAL), ((125, 14), BLUE_), ((925, 133), TEAL)]]).arrange(RIGHT, buff=1.0).move_to(DOWN*.3)
        tl = VGroup(*[T(s, 26, MUTED).next_to(f[i], UP, .35) for i, s in enumerate(["two-qubit gates", "links", "clock cycles"])])
        dv = T(r"largest change in any readout probability: $1.7\times10^{-16}$", 28, GOLD).move_to(DOWN*3.0)
        self.beat("Take the compiled Shor fifteen, base seven, and send it through the PRAMATRA compiler from part seven. | Two qubit gates fall from forty four to five. "
                  "| Heralded links fall from one hundred twenty five to fourteen. | Clock cycles fall from nine hundred twenty five to one hundred thirty three. "
                  "| And the transpiled circuit gives the same readout probabilities to within one part in ten to the sixteen, which is rounding error.",
                  None, [FadeIn(f[0]), FadeIn(tl[0])], [FadeIn(f[1]), FadeIn(tl[1])], [FadeIn(f[2]), FadeIn(tl[2])], FadeIn(dv))
        self.wipe()
        h0 = hist([199, 0, 184, 0, 207, 0, 187, 0], w=6.4, h=3.0, color=BLUE_).move_to(LEFT*2.8+DOWN*.5)
        hc = T(r"readout $y$, 777 kept runs of 800, ideal tiles (\%)", 24, MUTED).next_to(h0, UP, .4)
        cf = col(M(r"y/8 \in \{0,\ \tfrac{1}{4},\ \tfrac{1}{2},\ \tfrac{3}{4}\}", size=36), M(r"\tfrac{1}{4},\ \tfrac{3}{4} \;\Rightarrow\; r = 4", size=36, color=GOLD),
                 M(r"15 = 3 \times 5", size=40, color=TEAL), buff=.45).move_to(RIGHT*3.9+DOWN*.3)
        self.beat("Here is what it reads out. The control register has three bits, so y runs from zero to seven. | In the ideal run, seven hundred seventy seven of eight hundred runs are kept, "
                  "| and y lands only on zero, two, four and six, each about a quarter of the time. | Divide by eight and you get zero, a quarter, a half and three quarters. "
                  "| A quarter, or three quarters, has denominator four: r is four, | and fifteen is three times five.",
                  None, FadeIn(hc), LaggedStart(*[FadeIn(b, shift=UP*.2) for b in h0], lag_ratio=.1), FadeIn(cf[0]), FadeIn(cf[1]), FadeIn(cf[2]))
        wk = card("Why this is a weak test", r"Uniform over 0, 2, 4, 6 is what many broken machines would also give. This pattern cannot reveal sign errors.", w=5.6, color=CORAL, hs=28, bs=26).move_to(RIGHT*3.6+DOWN*.3)
        self.beat("But be careful. | This flat pattern over four even values is exactly what a lot of broken machines would also produce. "
                  "In particular it is blind to sign errors in the fusion links, the main error source of this chip. Shor for fifteen with base seven is a weak test.",
                  FadeOut(cf), FadeIn(wk))

        # ---------------- 4
        self.sec("Loss eats the runs")
        ax = Axes(x_range=[0, 10.5, 1], y_range=[0, 100, 20], x_length=7.2, y_length=4.4, tips=False,
                  axis_config=dict(color=MUTED, stroke_width=2)).move_to(LEFT*1.6+DOWN*.4)
        xl = VGroup(*[T(r"%d\%%" % v, 22, MUTED).next_to(ax.c2p(v, 0), DOWN, .15) for v in (0, 1, 3, 5, 10)])
        yl = VGroup(*[T("%d" % v, 22, MUTED).next_to(ax.c2p(0, v), LEFT, .15) for v in (0, 50, 100)])
        at_ = T(r"photon loss per component", 24, MUTED).next_to(ax, DOWN, .55); ay = T(r"kept runs (\%)", 24, MUTED).next_to(ax, UP, .2).align_to(ax, LEFT)
        v1 = lineplot(ax, [0, 1, 3, 5, 10], [97.1, 55.2, 19.8, 4.4, 0.0], CORAL)
        v2 = lineplot(ax, [1, 3, 5], [56.6, 14.1, 2.2], TEAL)
        lg = col(T(r"v1: 50\% links, 1242 photons", 24, CORAL), T(r"v2: boosted + GHZ-3, 698 photons", 24, TEAL), buff=.2).move_to(RIGHT*4.6+UP*1.6)
        self.beat("Now add photon loss, the enemy of every photonic machine. A run is kept only if every needed photon arrives and every link heralds. | "
                  "With the first generation tiles from the FDTD models, | the kept fraction falls from ninety seven percent with ideal tiles, | to fifty five percent at one percent loss, "
                  "twenty at three, four point four at five, | and exactly zero at ten percent. | The second generation, with boosted fusion and GHZ guarded leaves, "
                  "keeps a little more at one percent, fifty seven, and needs only six hundred ninety eight photons instead of twelve hundred forty two.",
                  None, [Create(ax), FadeIn(xl), FadeIn(yl), FadeIn(at_), FadeIn(ay)], Create(v1[0]), FadeIn(v1[1:4]), FadeIn(v1[4:]), [Create(v2), FadeIn(lg)])
        kb = T(r"the kept runs still give $r=4$: loss costs time, the survivors stay correct", 26, GOLD, w=4.0).move_to(RIGHT*4.9+DOWN*.6)
        self.beat("Notice the important point. Among the runs that survive, the readout is still right: at five percent loss, the thirty five kept runs still give r equals four. "
                  "| Loss does not make the answer wrong. It makes it expensive, exponentially so, because every gate adds more photons that all have to arrive.", None, FadeIn(kb))

        # ---------------- 5
        self.sec("Shor-21: the real test")
        lab = [str(i) for i in range(8)]
        hi = hist([239, 9, 44, 171, 21, 163, 41, 12], w=3.8, h=2.2, color=BLUE_, fs=18, labels=lab)
        hv1 = hist([10, 13, 9, 13, 17, 15, 10, 10], w=3.8, h=2.2, color=CORAL, fs=18, labels=lab)
        hv2 = hist([25, 2, 8, 23, 6, 10, 6, 5], w=3.8, h=2.2, color=TEAL, fs=18, labels=lab)
        G = VGroup(hi, hv1, hv2).arrange(RIGHT, buff=.65).move_to(DOWN*.3)
        cp = VGroup(*[T(s, 22, c, w=4.0).next_to(g, UP, .35) for s, c, g in [(r"ideal: peaks at 0, 3, 5", BLUE_, hi), (r"v1, 1\% loss: TVD 0.423, no factors", CORAL, hv1),
                                                                           (r"emitters + boosted: $r=3$, $21 = 3\times7$", TEAL, hv2)]])
        self.beat("Shor for twenty one, base four, is the real test, because its readout is uneven. | The ideal distribution has a tall peak at zero and two strong peaks at three and five. "
                  "Any error that scrambles phases flattens it. | With the first generation tiles at one percent loss, the kept runs are almost flat, the distance from the ideal "
                  "is zero point four two, and no factors come out. Visibility is the problem: each link uses several imperfect two photon merges. | "
                  "With deterministic emitters that need only one merge per link, plus boosted fusion, the peaks come back, r is three, and twenty one is three times seven.",
                  None, [FadeIn(hi), FadeIn(cp[0])], [FadeIn(hv1), FadeIn(cp[1])], [FadeIn(hv2), FadeIn(cp[2])])
        cf = M(r"\tfrac{3}{8} = [0;2,1,2] \to \tfrac{1}{2},\ \tfrac{1}{3}\qquad \tfrac{5}{8} = [0;1,1,1,2] \to \tfrac{2}{3}\qquad r = 3", size=34, color=GOLD).move_to(DOWN*3.1)
        self.beat("The continued fraction step is worth seeing once. | Three eighths has convergents one half and one third; five eighths gives two thirds. The denominator three is the period of four mod twenty one. "
                  "So this test is sharp: it separates hardware that keeps phases clean from hardware that does not, and the linear optical design needs a visibility above about zero point nine nine nine four to pass.",
                  None, Write(cf))

        # ---------------- 6
        self.sec("Blind Shor: 15, 21, 33, 35")
        rows = [("N", "a", "qubits", "QASM ops", "kept", "r", "hit rate", "result", "runtime"),
                ("15", "7", "11", "2039", "32/32", "4", r"78.1\%", r"$3\times5$", "70 s"),
                ("21", "2", "13", "6249", "32/32", "6", r"59.4\%", r"$3\times7$", "459 s"),
                ("33", "5", "15", "11989", "16/16", "10", r"68.8\%", r"$3\times11$", "2523 s"),
                ("35", "2", "15", "11854", "16/16", "12", r"68.8\%", r"$5\times7$", "2890 s")]
        tb = VGroup(*[VGroup(*[T(c, 26, GOLD if i == 0 else INK) for c in r]) for i, r in enumerate(rows)])
        xs = [-5.8, -4.8, -3.6, -2.0, -.3, 1.0, 2.4, 4.0, 5.7]
        for i, r in enumerate(tb):
            for j, c in enumerate(r): c.move_to([xs[j], 1.8-.75*i, 0])
        ln = Line([-6.4, 1.42, 0], [6.4, 1.42, 0], color=MUTED, stroke_width=1.5)
        self.beat("Now the honest version. | Generic Beauregard circuits, which do not know the factors, were compiled down through GDSII layout, replayed against fourth order FDTD tile models, "
                  "and run end to end. | Fifteen, with eleven qubits and about two thousand operations, gives r four. | Twenty one, with thirteen qubits and six thousand operations, gives r six. "
                  "| Thirty three and thirty five, with fifteen qubits and about twelve thousand operations each, give r ten and r twelve, | and all four factorizations come out right.",
                  None, [FadeIn(tb[0]), Create(ln)], FadeIn(tb[1]), FadeIn(tb[2]), [FadeIn(tb[3]), FadeIn(tb[4])], [c.animate.set_color(TEAL) for r in tb[1:] for c in r[7:8]])
        ck = T(r"but: 16 to 32 shots, FDTD tile model without the loss sweep; ``kept'' is not a loss result", 26, CORAL, w=12.5).move_to(DOWN*2.6)
        self.beat("Read the small print in the same table. | Only sixteen to thirty two shots were run for each N, because each blind run takes between one and fifty minutes to simulate. "
                  "The kept column is under the FDTD tile model without the loss sweep, so thirty two of thirty two does not mean the chip survives loss. "
                  "These runs show that the whole toolchain, from generic arithmetic to clocked chip events, is correct. They do not show a lossy chip factoring thirty five.",
                  None, FadeIn(ck))
        self.wipe()
        cfr = VGroup(*[box(col(M(r"N=%d" % n, size=32, color=GOLD), M(r"r=%d" % r, size=32), M(r"\gcd(%d^{%d}\pm1,\,%d)" % (a, r//2, n), size=28, color=MUTED),
                                 M(s, size=32, color=TEAL), buff=.2, edge=ORIGIN), PAL[i], buff=.25) for i, (n, a, r, s) in enumerate([(15, 7, 4, r"3\times5"), (21, 2, 6, r"3\times7"), (33, 5, 10, r"3\times11"), (35, 2, 12, r"5\times7")])]).arrange(RIGHT, buff=.4).move_to(UP*.5)
        pl = T(r"plan size on the chip: 13681 PRAMATRA operations for $N=15$, 86009 for $N=33$", 28, MUTED).move_to(DOWN*2.3)
        self.beat("For each blind run the last step is the same classical trick: | raise the base to half the period, add or subtract one, and take a gcd with N. "
                  "| On the chip side, the plans are large: thirteen and a half thousand operations for fifteen and eighty six thousand for thirty three. "
                  "That is the scale at which photon loss, from the previous section, becomes the deciding question.",
                  None, LaggedStart(*[FadeIn(c, shift=UP*.2) for c in cfr], lag_ratio=.25), FadeIn(pl))

        # ---------------- 7
        self.sec("What the runs show, and what they do not")
        yes = card("Shown (in simulation)", r"the compiler, router, controller and event replay are correct end to end; blind circuits for 15, 21, 33, 35 give the right periods; v2 tiles recover $21 = 3\times7$", w=5.6, color=TEAL, hs=28, bs=25)
        no = card("Not shown", r"no chip was built and no photon was detected; the compiled 15 and 21 circuits use the known answer; blind runs use 16 to 32 shots and no loss sweep; at 10\% loss nothing survives", w=5.6, color=CORAL, hs=28, bs=25)
        VGroup(yes, no).arrange(RIGHT, buff=.5, aligned_edge=UP).move_to(UP*.2)
        self.beat("So let me put the two lists side by side. | What is shown, in simulation: the toolchain is correct from source code to clocked events, blind circuits give the right periods, "
                  "and the second generation design passes the uneven twenty one test. | What is not shown: no chip exists and no photon has been detected. "
                  "The compiled circuits already contain the answer. The blind runs are a handful of shots without loss. And at ten percent loss, nothing survives at all. "
                  "| Any claim stronger than the left column is not supported by this work.",
                  None, FadeIn(yes), FadeIn(no), Indicate(no, color=CORAL, scale_factor=1.03))
        nx = T(r"next steps: a blind run with the loss sweep, more shots, and a measured device", 28, GOLD, w=12).move_to(DOWN*2.6)
        self.beat("What would make the result stronger? | Three things, in order of difficulty. Run the blind circuits with the loss sweep switched on, so we learn how many photons a real factorization costs. "
                  "Run many more shots, so the hit rates have error bars worth quoting. And, hardest of all, build the chip and measure it.", None, FadeIn(nx))

        self.closing("Here is what to keep from part ten.| Shor reduces factoring to finding a period; the quantum circuit only finds r.| "
                     "Compiled demonstrators encode the answer, and Shor fifteen's flat readout is a weak test; Shor twenty one's uneven peaks are the real one.| "
                     "Blind circuits for fifteen, twenty one, thirty three and thirty five give the right periods through the full toolchain, with few shots and no loss.| "
                     "Loss does not corrupt the survivors, it removes them: four percent kept at five percent loss, none at ten.",
                     r"Shor = period finding; the quantum part only finds $r$",
                     r"Shor-15 is a weak test; Shor-21's uneven peaks are the real one",
                     r"Blind 15, 21, 33, 35 factor correctly in simulation: 16 to 32 shots, no loss",
                     r"Loss removes runs: 4.4\% kept at 5\% loss, 0 at 10\%")
