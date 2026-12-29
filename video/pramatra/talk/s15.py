from common import *

def gap(name, now, target, unit, color, w=8.0, log=True, lo=None, hi=None):
    """a horizontal gap bar: where we are (coral) against where we must be (lime)"""
    lo = lo if lo is not None else min(now, target)/3; hi = hi if hi is not None else max(now, target)*1.5
    f = (lambda v: (math.log10(v)-math.log10(lo))/(math.log10(hi)-math.log10(lo))) if log else (lambda v: (v-lo)/(hi-lo))
    base = Line(LEFT*w/2, RIGHT*w/2, color=MUTED, stroke_width=3)
    pn, pt = LEFT*w/2+RIGHT*w*f(now), LEFT*w/2+RIGHT*w*f(target)
    a = Dot(pn, radius=.13, color=CORAL); b = Dot(pt, radius=.13, color=LIME)
    span = Line(pt, pn, color=CORAL, stroke_width=8, stroke_opacity=.5)
    ln = T(r"now %s" % now_s(now, unit), 22, CORAL).next_to(a, UP, .2)
    lt = T(r"target %s" % now_s(target, unit), 22, LIME).next_to(b, DOWN, .2)
    nm = T(r"\textbf{%s}" % name, 26, color).next_to(base, LEFT, .4)
    g = VGroup(nm, base, span, a, b, ln, lt); g.parts = (nm, base, a, b, span, ln, lt); return g
def now_s(v, u):
    return (("%g" % v) + u).replace("%", r"\%")

class S15(Talk):
    num, title, sub = 15, "Limits and open problems", "a blunt account of what is not done"
    def construct(self):
        self.opening("Part fifteen is the honest part. | Fourteen parts have shown designs, simulations and plots. "
                     "Now we list, without softening, what is missing between those simulations and a working quantum computer.")

        # ---------------- 1. nothing built ----------------
        self.sec("Nothing has been built")
        items = [("chip", "PIC ASIC"), ("source", "pair sources"), ("det", "detectors"), ("fpga", "FPGA firmware"), ("asic", "decoder ASIC")]
        boxes = VGroup(*[box(T(b, 28), MUTED) for _, b in items]).arrange(RIGHT, buff=.4).move_to(UP*1.2)
        if boxes.width > 13: boxes.scale_to_fit_width(13)
        st = T(r"\textbf{SIMULATION ONLY}", 40, CORAL).move_to(DOWN*.4)
        self.beat("Start with the plainest fact. | The chip, the photon sources, the detectors, the FPGA firmware and the decoder ASIC: none of them has been built. | "
                  "No chip has been fabricated, and no photon has been detected.", None, FadeIn(boxes, lag_ratio=.2), st)
        lst = side(T(r"FDTD fields and tile S-matrices", 26, MUTED), T(r"Monte-Carlo QEC and the .qpue replay", 26, MUTED),
                   T(r"GDSII with DRC/LVS against an \textbf{assumed} 27-rule deck", 26, MUTED), x=-5.5, y=-1.2, buff=.25)
        self.beat("What exists is simulation: | field solves and S matrices, Monte Carlo error correction and event replay, | "
                  "and generated layout, checked against a design rule deck that is itself assumed, not a foundry's.", None, [FadeIn(lst[0]), FadeIn(lst[1])], FadeIn(lst[2]))
        self.beat("So whenever this film said verified, read: verified in simulation. | And words like fault tolerant, production ready, or quantum advantage do not apply to anything here.", Indicate(st, color=CORAL), None)

        # ---------------- 2. loss ----------------
        self.sec("Gap 1: loss")
        g1 = gap("link photon loss", 6.55, 1.0, "%", CORAL, lo=.3, hi=30).move_to(UP*1.3+RIGHT*1.2)
        self.beat("The first and largest gap is loss. | The best link design loses six point five five percent of its photons. | "
                  "The website audit sets the target at one percent or less, a factor of six and a half.", [FadeIn(g1.parts[0]), FadeIn(g1.parts[1])],
                  [FadeIn(g1.parts[2]), FadeIn(g1.parts[5])], [FadeIn(g1.parts[3]), FadeIn(g1.parts[6]), Create(g1.parts[4])])
        surv = M(r"0.9345^{10}\approx 0.51", r"\qquad 0.99^{10}\approx 0.90", size=36).move_to(DOWN*.4+RIGHT*1.2)
        self.beat("Why does a factor of six and a half matter so much? Because loss compounds. | A photon that crosses ten links at six and a half percent each survives only about half the time; "
                  "at one percent each, ninety percent survive. | And error correction needs every photon of a round, so the gap in the code's failure rate is far larger than six and a half.",
                  None, surv[0], surv[1])
        self.play(FadeOut(surv), run_time=.4)
        g2 = gap("end-to-end loss", 23.45, 2.5, "%", CORAL, lo=.3, hi=60).move_to(DOWN*1.4+RIGHT*1.2)
        self.beat("The monograph measures it differently. | Its targets are below two and a half percent for guarded leaves and ten point four percent for fusion based schemes, "
                  "while the demonstrated end to end figure in simulation is twenty three point four five percent.", None, FadeIn(g2))
        nt = T(r"Two sources, two targets: $\le$1.0\% (web audit) and $<$2.5\% (monograph, guarded leaves).", 24, MUTED).to_edge(DOWN, buff=.35)
        self.beat("The two sources use different targets, one percent and two and a half percent, | and I quote each with its source rather than invent a single number.", None, nt)
        ph = card("Phase-1A reality", r"link loss 65.5\%: only a \textbf{2-photon} demonstration. Four independent photons need Phase-1B.", 9.5, GOLD)
        self.wipe(); ph.move_to(ORIGIN)
        self.beat("And for the first, cheap benchtop build, the link loss is sixty five and a half percent. | "
                  "That is enough to show two photons interfering, and nothing more. Four photon interference from independent sources needs the Phase one B upgrade.", None, ph)

        # ---------------- 3. sign errors ----------------
        self.sec("Gap 2: sign errors in GHZ assembly")
        hm = VGroup(*[Circle(.25, color=TEAL, stroke_width=3) for _ in range(13)]).arrange(RIGHT, buff=.12).move_to(UP*1.6)
        hl = T(r"5--13 HOM merges per link", 26, TEAL).next_to(hm, DOWN, .3)
        self.beat("The second gap is quieter but just as serious. | Building a three photon GHZ state from linear optics takes five to thirteen Hong Ou Mandel merges per link, "
                  "and every merge can flip a sign without any detector noticing.", None, [FadeIn(hm, lag_ratio=.1), FadeIn(hl)])
        g3 = gap("merge sign error", 25, 1, r"$\times$", CORAL, lo=.3, hi=60).move_to(DOWN*.6+RIGHT*1.2)
        self.beat("The audit places the linear optical assembly at twenty five times over threshold. | "
                  "To close it, the merge error must drop to about three to six parts in ten thousand, or the GHZ states must come from deterministic emitters instead.", FadeIn(g3), None)
        nt = T(r"An ``8--25$\times$'' range has no source line; only 25$\times$ was found.", 24, MUTED).to_edge(DOWN, buff=.4)
        self.beat("A note on sourcing: | a range of eight to twenty five times has been quoted, but only the twenty five times figure has a source line.", None, nt)

        # ---------------- 4. detectors and timing ----------------
        self.sec("Gap 3: detectors and timing")
        c1 = card(r"Grice 75\% needs PNR", r"Boosted fusion needs true photon-number-resolving detectors. With click detectors it falls below 28\%.", 5.6, BLUE_)
        c2 = card("Timing lock", r"Without an active fibre timing lock, ensemble yield is $\le$0.2\%. With a $<$0.4 ps lock: 94.6\%.", 5.6, VIO)
        row(c1, c2, buff=.5).move_to(UP*.6)
        self.beat("Third: detectors and timing. | The seventy five percent Grice boosted fusion, used throughout, assumes detectors that count photons. "
                  "With ordinary click detectors, the success rate falls below twenty eight percent.", None, c1)
        self.beat("And sixteen chips only work together if their photons arrive within a fraction of a picosecond. | "
                  "Without an active timing lock, the simulated yield of a sixteen chip ensemble is at most two tenths of a percent; with a sub picosecond lock it is ninety four point six percent.", None, c2)
        d = card("Decoder", r"CPU decoder: $\rho$ = 1577.6 for d = 11 (falls behind). 100$\times$ FPGA: $\rho$ = 15.78, still needs a parallel pipeline.", 11.5, CORAL).to_edge(DOWN, buff=.5)
        self.beat("The decoder has the same problem in software. | For distance eleven, a CPU decoder is fifteen hundred times too slow, and even a hundred times faster FPGA is still sixteen times too slow without a parallel pipeline. "
                  "And the seven nanometre decoder ASIC is an analytical model; no R T L or synthesis exists.", None, d)

        # ---------------- 5. Shor ----------------
        self.sec("Gap 4: what the Shor runs show")
        k = [0.0, 1, 2, 5, 10]
        A = Axes(x_range=[0, 11, 5], y_range=[0, 1.05, .5], x_length=5.5, y_length=3, tips=False, axis_config=dict(color=MUTED)).move_to(LEFT*3.4+DOWN*.6)
        xl = T(r"photon loss (\%)", 22, MUTED).next_to(A, DOWN, .3)
        pts = [(0, .971), (1, .552), (3, .198), (5, .044), (10, 0.0)]   # shor.txt N=15, v1 FDTD tiles, merge 0.0025
        cur = VGroup(VMobject(color=GOLD, stroke_width=3).set_points_as_corners([A.c2p(x, y) for x, y in pts]), *[Dot(A.c2p(x, y), color=GOLD, radius=.08) for x, y in pts])
        lab = VGroup(T(r"4.4\% at 5\%", 22, GOLD).next_to(A.c2p(5, .044), UR, .15), T(r"0 at 10\%", 22, GOLD).next_to(A.c2p(10, 0), UP, .45))
        yl = T("kept fraction", 22, MUTED).rotate(PI/2).next_to(A, LEFT, .3)
        self.beat("Fourth, Shor's algorithm from part ten, factoring fifteen. | The fraction of runs that survive post selection is ninety seven percent with ideal tiles, fifty five percent at one percent loss, twenty percent at three, four point four percent at five, and zero at ten percent.",
                  [Create(A), FadeIn(xl), FadeIn(yl)], [FadeIn(cur), FadeIn(lab)])
        sl = side(T(r"compiled demonstrators use the known answer", 26), T(r"the statistical audit is noiseless", 26), T(r"blind runs use only 16--32 shots", 26),
                  T(r"Bell tests leave the detection loophole open", 26), x=.9, y=1.8, buff=.4)
        self.beat("Four caveats belong next to every Shor result. | The compiled demonstrators use the known answer, as all small Shor demonstrations do. | "
                  "The statistical audit is noiseless. | The blind runs use sixteen to thirty two shots. And the Bell tests leave the detection loophole open.",
                  None, FadeIn(sl[0]), FadeIn(sl[1]), [FadeIn(sl[2]), FadeIn(sl[3])])

        self.beat("Why does the known answer matter? | A compiled Shor circuit for fifteen is built knowing that the period is four, so it never has to find a period it does not already know. "
                  "That is fine for testing the hardware path, and it is how every small Shor demonstration in the literature works, | but it is not evidence that the machine can factor. "
                  "The blind runs of part ten are closer to the real test, and they are still small and noiseless in their statistics.", None, None, None)

        # ---------------- 6. sim gaps ----------------
        self.sec("Gap 5: simulations still to run")
        cs = side(card("Full 3D FDTD", r"the 8-mode shuffle, the trident taper and the GHz RF electro-optic section still need full 3D solves before sign-off.", 11, TEAL, bs=28),
                  card("Sinai QRNG", r"needs Cu mirrors and active photodiodes, which a passive MPW run does not offer.", 11, VIO, bs=28),
                  card("GB-BCH distances", r"only randomized upper bounds, not proven distances.", 11, BLUE_, bs=28), x=-5.6, y=2.6, buff=.4)
        self.beat("Fifth, even the simulations are not finished. | The eight mode shuffle, the trident taper and the radio frequency electro optic section still need full three dimensional F D T D before sign off. | "
                  "The Sinai random number generator needs copper mirrors and active photodiodes that a passive multi project wafer cannot offer. | "
                  "And the distances quoted for the generalized bicycle BCH codes are randomized upper bounds, not proofs.", None, cs[0], cs[1], cs[2])

        # ---------------- 6b. scale-out assumptions ----------------
        self.sec("Gap 6: the scale-out assumptions")
        cs = side(card("Seams are borrowed numbers", r"5.4\% loss and 0.28\% sign error per seam come from the literature, not from a PRAMATRA fibre attach.", 11, CORAL, bs=28),
                  card("QLDPC needs perfect seams", r"direct seams: 99.6\% failure; distillation only helps once $V \ge 0.9998$.", 11, VIO, bs=28),
                  card("Size", r"256 logical qubits at d=12 need 364--546 chiplets: a machine two orders of magnitude beyond the bench.", 11, GOLD, bs=28), x=-5.6, y=2.6, buff=.4)
        self.beat("Sixth, the scale out study of part fourteen rests on assumptions that no experiment here has tested. | "
                  "The seam numbers, five point four percent loss and twenty eight hundredths of a percent sign error, are taken from the literature, not measured on this design's fibre attach. | "
                  "The high rate bicycle codes fail ninety nine point six percent of the time with direct seams, and distillation only rescues them once two photon visibility reaches ninety nine point nine eight percent. | "
                  "And the target of two hundred fifty six logical qubits needs three hundred sixty four to five hundred forty six chiplets, each one of them a working copy of a chip that has not been made once.",
                  None, cs[0], cs[1], cs[2])

        # ---------------- 6c. words ----------------
        self.sec("Words this project must not use")
        ws = VGroup(*[T(w, 34) for w in ["fault-tolerant", "production ASIC", "foundry-ready", "verified closure of all five gates", "quantum advantage"]]).arrange(DOWN, buff=.38).move_to(UP*.2)
        xs = VGroup(*[Line(w.get_left()+LEFT*.15, w.get_right()+RIGHT*.15, color=CORAL, stroke_width=5) for w in ws])
        self.beat("Some phrases appear in the project's own documents that the evidence does not support. | "
                  "Fault tolerant. Production A S I C. Foundry ready. Verified closure of all five gates. Quantum advantage. | "
                  "Each of these rests on simulation below the scale where it would matter, so each is struck out here, and should be struck out in the papers too.",
                  None, FadeIn(ws, lag_ratio=.3), RT(2, *[Create(x) for x in xs]))

        # ---------------- 7. the gap chart ----------------
        self.sec("The gap chart")
        G = VGroup(gap("loss / link", 6.55, 1.0, "%", CORAL, w=7, lo=.3, hi=30), gap("end-to-end", 23.45, 2.5, "%", CORAL, w=7, lo=.3, hi=60),
                   gap("sign error", 25, 1, r"$\times$", CORAL, w=7, lo=.3, hi=60), gap("click fusion", 28, 75, "%", BLUE_, w=7, lo=10, hi=100))
        for i, g in enumerate(G): g.move_to(RIGHT*1.4+UP*(2.0-1.55*i))
        self.beat("Here is everything on one chart, on a log scale. | Coral is where the design is now; green is where it must be. "
                  "Loss per link, six and a half times too high. End to end loss, nine times. Sign errors, twenty five times. "
                  "And fusion with click detectors, under a third of what the design assumes.", None, RT(3, *[FadeIn(g) for g in G]))
        w = T(r"Gaps of 3--25$\times$, in hardware that does not exist yet.", 30, GOLD).to_edge(DOWN, buff=.3)
        self.beat("These are gaps of three to twenty five times, | in hardware that does not exist yet. That is the honest distance between this design and a fault tolerant machine.", None, w)

        # ---------------- 8. roadmap ----------------
        self.sec("What would close the gaps")
        steps = [("Phase-1A", "2-photon bench demo, 810 nm, $<$\\$20k"), ("Phase-1B", "+\\$95k: pulsed pump, 2nd source, 12 more SPADs"),
                 ("1310 nm", "PNR SNSPDs at 2 K, Er:TFLN emitters"), ("Scale", "1 GHz FPGA, decoder ASIC, Palomar OCS")]
        tl = Line(LEFT*6, RIGHT*6, color=MUTED, stroke_width=3).move_to(UP*.3)
        nodes = VGroup()
        for i, (a, b) in enumerate(steps):
            x = -4.5+3*i
            nodes.add(VGroup(Dot([x, .3, 0], radius=.14, color=PAL[i]), T(r"\textbf{%s}" % a, 26, PAL[i]).move_to([x, 1.0, 0]), T(b, 21, w=2.7).move_to([x, -.75, 0])))
        self.beat("The sources describe a four phase road map, from twenty twenty seven onward. | First, a two photon demonstration on a bench for under twenty thousand dollars. | "
                  "Then Phase one B, ninety five thousand dollars more, for four photon interference.", Create(tl), nodes[0], nodes[1])
        self.beat("Then the move to thirteen ten nanometres, with photon number resolving superconducting detectors and erbium emitters, which attack the sign error and the detector gap. | "
                  "And finally the fast controller, the decoder ASIC, and the Palomar switch that part fourteen needs.", nodes[2], nodes[3])
        self.beat("Notice the order. | Every phase first tests a number that this film quoted from simulation: the link loss, the visibility, the merge sign error, the seam loss, "
                  "and only then spends money on the next. If Phase one A shows a loss far above the model, the right response is to fix the model, not to scale the machine.", None, None)
        f = T(r"Each step is a measurement that could prove the simulations wrong.", 28, GOLD).to_edge(DOWN, buff=.5)
        self.beat("Every one of those steps is an experiment that could prove these simulations wrong. | That is how it should be.", None, f)

        self.closing("To remember from part fifteen. | Nothing is built: every result in this film is a simulation. | "
                     "Loss is six and a half to nine times above target, and sign errors twenty five times. | "
                     "Boosted fusion needs photon counting detectors, and many chips need a sub picosecond timing lock. | "
                     "The next real step is a two photon bench demonstration, and every step after it is a test.",
                     r"Nothing fabricated; DRC deck assumed; all results are simulations.",
                     r"Loss 6.55\% vs $\le$1\% per link; GHZ sign errors 25$\times$ over threshold.",
                     r"Grice 75\% needs PNR (clicks: $<$28\%); timing lock or yield $\le$0.2\%.",
                     r"Next: a 2-photon Phase-1A bench demo, then test each claim.")
