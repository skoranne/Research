from common import *
import csv

class S11(Talk):
    num, title, sub = 11, "Debug and verification", "tests, mutations, cross-checks, and the bugs they caught"
    def construct(self):
        self.opening("Part eleven. A simulated quantum computer is only as good as the code that simulates it. "
                     "Every number in this film came out of a program, and programs have bugs. This part is about how the PRAMATRA project looks for them, "
                     "which bugs it actually found, and what the word verified does, and does not, mean here.")

        # ---------------- 1
        self.sec("Three rules")
        r = VGroup(card("1. Test before every commit", r"\texttt{tools/test\_all.sh}: core suite and studio suite, fast tier", w=3.7, color=BLUE_, hs=26, bs=24),
                   card("2. Goldens move on purpose", r"a pinned number changes only with \texttt{MF\_UPDATE\_GOLDEN=1}, explained in the commit", w=3.7, color=GOLD, hs=26, bs=24),
                   card("3. Every area gets mutations", r"plant bugs on purpose; the tests must catch every one", w=3.7, color=CORAL, hs=26, bs=24)).arrange(RIGHT, buff=.35, aligned_edge=UP).move_to(UP*.4)
        self.beat("The project runs on three simple rules. | First, the whole regression suite runs before every commit. One script runs the core solver tests and the studio tests. "
                  "| Second, golden numbers, the validated values that the paper quotes, may only change on purpose. You have to set a flag, and say why in the commit message. "
                  "A failing test is never loosened to make it pass. | Third, every new area of code comes with a mutation file: a list of bugs planted on purpose, which the tests must catch.",
                  None, FadeIn(r[0]), FadeIn(r[1]), FadeIn(r[2]))
        flow = VGroup(*[box(T(s, 24), c, buff=.18) for s, c in [("edit", MUTED), (r"\texttt{test\_all.sh}", BLUE_), ("goldens", GOLD), ("mutations", CORAL), ("commit", TEAL)]]).arrange(RIGHT, buff=.5).move_to(DOWN*2.6)
        fa = VGroup(*[Arrow(flow[i].get_right(), flow[i+1].get_left(), buff=.05, color=MUTED) for i in range(4)])
        dot = Dot(flow[0].get_center(), .12, color=GOLD)
        self.beat("So a change travels a fixed path. | It is edited, tested, compared against the goldens, checked against its mutations, | and only then committed.",
                  None, [FadeIn(flow), Create(fa), FadeIn(dot)], RT(3, Succession(*[dot.animate.move_to(f.get_center()) for f in flow[1:]])))

        # ---------------- 2
        self.sec("Mutation testing")
        code = col(T(r"\texttt{neighbours(s) = up, down, left, right}", 28, TEAL), buff=.2).move_to(UP*2.0)
        mut = T(r"\texttt{neighbours(s) = up, down, left, right, \textbf{diagonals}}", 28, CORAL).move_to(UP*2.0)
        tests = VGroup(*[box(T(s, 22), BLUE_, buff=.14) for s in ["router tests", "swap counts", "chip audit", "loss budget"]]).arrange(RIGHT, buff=.4).move_to(UP*.3)
        ko = VGroup(*[T(r"\textbf{FAIL}", 22, CORAL).next_to(t, DOWN, .2) for t in tests])
        res = T(r"mutant \emph{killed}: at least one test failed", 30, GOLD).move_to(DOWN*1.3)
        self.beat("Mutation testing answers a simple question: would my tests notice if the code were wrong? | Take an idea from the four by four router: a site's neighbours are up, down, left and right. "
                  "| Now plant a bug. Let the diagonals count as neighbours too. | Run the tests. | If the router tests, the swap counts, or the chip audit now fail, the mutant is killed. "
                  "| If every test still passes, the tests are too weak, and that is itself a bug to fix.",
                  None, FadeIn(code), Transform(code, mut), FadeIn(tests), LaggedStart(*[FadeIn(k) for k in ko], lag_ratio=.2), FadeIn(res))
        self.wipe()
        names = ["diagonal sites count as neighbours", "swap without its middle cx", "swap forgets the qubit it displaces", "measurement left on the old site",
                 "router stops one step early", "detector loss ignored", "seam loss not applied", "flagged errors stay unseen", "distillation ignored on seams", "heralded seam still adds direct loss"]
        ml = col(*[T(r"\texttt{%s}" % n, 22) for n in names], buff=.16).move_to(LEFT*2.6+DOWN*.4)
        ck = VGroup(*[T(r"\textbf{killed}", 22, TEAL).move_to([2.6, m.get_y(), 0]) for m in ml])
        hd = T(r"from \texttt{test/mutations\_qpu44.jl}", 26, MUTED).move_to(UP*2.75+LEFT*2.6)
        cnt = card("In the repository", r"39 mutation files, about 190 named mutants; one file per area: oneway, qpu44, qpuclock, qpuqec, tlsqpu, cvqpu, \dots", w=3.6, color=GOLD, hs=26, bs=22).move_to(RIGHT*5.0+UP*.2)
        self.beat("Here are some real mutants, from the file for the four by four chip. | Swap without its middle CNOT. A swap that forgets the qubit it displaces. "
                  "A measurement left on the old site. A router that stops one step early. Detector loss ignored. Seam loss not applied. Distillation ignored on the seams. "
                  "| Each one is a plausible mistake a tired programmer might make. | And every one is killed by the test suite. | Across the repository there are thirty nine such files "
                  "with almost two hundred named mutants.",
                  FadeIn(hd), LaggedStart(*[FadeIn(m, shift=RIGHT*.1) for m in ml], lag_ratio=.12), None, LaggedStart(*[FadeIn(c) for c in ck], lag_ratio=.1), FadeIn(cnt))

        # ---------------- 3
        self.sec("Cross-checking against an independent simulator")
        a = box(T(r"PRAMATRA model\\links, heralds, Pauli frame", 26), TEAL, buff=.25).move_to(LEFT*3.6+UP*1.6)
        b = box(T(r"MINSPM\\state-vector simulator", 26), BLUE_, buff=.25).move_to(RIGHT*3.6+UP*1.6)
        q = box(T(r"same OpenQASM file", 26), GOLD, buff=.2).move_to(UP*3.0)
        cmp_ = box(T(r"compare every readout probability", 26), CORAL, buff=.2).move_to(DOWN*.1)
        ar = VGroup(Arrow(q.get_bottom(), a.get_top(), color=MUTED, buff=.08), Arrow(q.get_bottom(), b.get_top(), color=MUTED, buff=.08),
                    Arrow(a.get_bottom(), cmp_.get_left(), color=MUTED, buff=.08), Arrow(b.get_bottom(), cmp_.get_right(), color=MUTED, buff=.08))
        self.beat("Unit tests check pieces. To check the whole machine model, we need a second opinion. | The same OpenQASM file is run two ways. "
                  "| Once through the PRAMATRA model, with its links, heralds and Pauli frame corrections, | and once through MINSPM, an ordinary state vector simulator that knows nothing about photons. "
                  "| Then every readout probability is compared. If the photonic model is right, they must agree to rounding error.",
                  None, FadeIn(q), [Create(ar[0]), FadeIn(a)], [Create(ar[1]), FadeIn(b)], [Create(ar[2:]), FadeIn(cmp_)])
        res2 = VGroup(card("18 named circuits", r"Bell to \texttt{bv100} (101 qubits) and \texttt{adder32} (66 qubits, 1475 links): all AGREE", w=3.7, color=TEAL, hs=26, bs=23),
                      card("Random fuzzing", r"60 of 60 random circuits agree, worst $|\Delta\psi| = 1.3\times10^{-14}$", w=3.7, color=BLUE_, hs=26, bs=23),
                      card("Planted bugs", r"37 of 37 single-gate bugs detected by the comparison", w=3.7, color=CORAL, hs=26, bs=23)).arrange(RIGHT, buff=.3, aligned_edge=UP).move_to(DOWN*2.35)
        self.beat("Three results. | Eighteen named circuits, from a Bell pair up to Bernstein Vazirani on one hundred and one qubits and a thirty two bit adder with nearly fifteen hundred links, all agree. "
                  "| Sixty random circuits, drawn from the full gate library, all agree, to about one part in ten to the fourteen. | And the comparison itself is tested: "
                  "thirty seven single gate bugs were planted in circuits, and all thirty seven were detected.",
                  None, FadeIn(res2[0]), FadeIn(res2[1]), FadeIn(res2[2]))

        # ---------------- 4
        self.sec("The full corpus")
        rows = list(csv.DictReader(open(os.path.join(DATA, "p11_regression.csv"))))
        ax = Axes(x_range=[0, 4.5, 1], y_range=[0, 6, 1], x_length=7.4, y_length=4.6, tips=False, axis_config=dict(color=MUTED, stroke_width=2)).move_to(LEFT*2.0+DOWN*.35)
        xl = VGroup(*[M("10^{%d}" % v, size=24, color=MUTED).next_to(ax.c2p(v, 0), DOWN, .15) for v in range(5)])
        yl = VGroup(*[M("10^{%d}" % v, size=24, color=MUTED).next_to(ax.c2p(0, v+17), LEFT, .15) for v in (-16, -14, -12)])
        xt = T(r"links in the compiled circuit", 24, MUTED).next_to(ax, DOWN, .6); yt = T(r"largest probability deviation vs MINSPM", 24, MUTED).next_to(ax, UP, .2).align_to(ax, LEFT)
        pts = VGroup()
        for r_ in rows:
            if r_["status"] != "AGREE": continue
            L = max(float(r_["links"] or 1), 1); d = max(float(r_["dev_std"] or 0), 1e-17)
            pts.add(Dot(ax.c2p(min(math.log10(L), 4.45), max(min(math.log10(d), -11.05), -17)+17), .045, color=TEAL, fill_opacity=.8))
        st = col(T(r"\textbf{348 files, 7 corpora}", 28, GOLD), T(r"284 AGREE", 28, TEAL), T(r"0 DIFFER", 28, CORAL),
                 T(r"64 skipped: QASM 3 (15), refused (17), too entangled (10), too long (22)", 22, MUTED, w=3.9), buff=.28).move_to(RIGHT*4.9+UP*.6)
        self.beat("Then the comparison was run on everything we could find: three hundred forty eight QASM files from seven collections, including the QASMBench suite. | "
                  "Each dot is one circuit that ran. Across, the number of links it compiled to; up, the worst probability difference against the reference. | "
                  "Two hundred eighty four agree. | None differ. | Sixty four were skipped, and the reasons are listed, not hidden: QASM three syntax, circuits the compiler refuses, "
                  "states too entangled for the reference simulator, or circuits too long to run.",
                  FadeIn(st[0]), [Create(ax), FadeIn(xl), FadeIn(yl), FadeIn(xt), FadeIn(yt), LaggedStart(*[FadeIn(p) for p in pts], lag_ratio=.004)], FadeIn(st[1]), FadeIn(st[2]), FadeIn(st[3]))
        ex = T(r"up to 500 qubits and 20806 links; worst deviation $2.6\times10^{-13}$", 24, GOLD, w=3.9).move_to(RIGHT*4.9+DOWN*2.2)
        self.beat("The largest verified circuit has five hundred qubits, and the largest has more than twenty thousand links. | The worst difference is a few parts in ten to the thirteen, "
                  "which is floating point rounding piled up over twenty thousand steps. | The same run also replayed the binary event files of one hundred seventy seven circuits exactly, "
                  "and checked the four by four router on ninety six. | Notice the row of dots along the bottom: those circuits show no difference at all in double precision, among them the two qubit Grover search and the thirty two bit adder.", None, FadeIn(ex), None, None)

        # ---------------- 5
        self.sec("Bugs that were found")
        bugs = [("chip2d monitor 0.48 um from the source", r"$|S|^2 = 1.0012$: a passive device with gain"),
                (r"linearised \texttt{chip\_dn}", r"+0.0101 rad phase error"),
                ("4-outcome trim", "branch jump in the calibration"),
                ("v1 untrimmed tile", r"fidelity $F = 0.30$"),
                ("greedy router on QPE-1/3", "3 of 1200 runs survived"),
                (r"\texttt{append!} in the [[144,12,12]] decoder", r"out of memory $\to$ UInt64 bitvectors: $<$1 MB, 40 ms")]
        tb = VGroup()
        for i, (a_, b_) in enumerate(bugs):
            y = 2.3-.85*i
            tb.add(VGroup(T(a_, 24, GOLD, w=5.0).move_to([-3.5, y, 0]), T(b_, 24, w=6.2).move_to([3.2, y, 0])))
        hd2 = VGroup(T(r"\textbf{bug}", 24, MUTED).move_to([-3.5, 3.05, 0]), T(r"\textbf{symptom, and the fix}", 24, MUTED).move_to([3.2, 3.05, 0]))
        self.beat("Now the honest part: these checks found real bugs, and the project keeps a list of them. | "
                  "A field monitor placed too close to the source made a passive chip show a power gain of one point two parts per thousand, which is impossible. | "
                  "A linearised refractive index formula gave a phase error of a hundredth of a radian. | A four outcome trim calibration jumped between branches. "
                  "| The first, untrimmed link tile had a fidelity of only zero point three. | A greedy router left three surviving runs out of twelve hundred on a phase estimation circuit. "
                  "| And a decoder that grew its arrays one element at a time ran out of memory on the gross code, until it was rewritten with sixty four bit words: under a megabyte, forty milliseconds.",
                  FadeIn(hd2), FadeIn(tb[0]), FadeIn(tb[1]), FadeIn(tb[2]), FadeIn(tb[3]), FadeIn(tb[4]), FadeIn(tb[5]))
        self.wipe()
        more = VGroup(card("pic2d modal weights", r"modal-weight bug in the 2D PIC solver, fixed in commit \texttt{8d7662b}", w=3.7, color=BLUE_, hs=26, bs=23),
                      card("Optical multiplier", r"output was flat; after the fix the residual is 0.0012", w=3.7, color=TEAL, hs=26, bs=23),
                      card("MINSPM failures", r"four failing circuits archived as \texttt{minspm\_error\_\{275,287,391,398\}.qasm}", w=3.7, color=CORAL, hs=26, bs=23)).arrange(RIGHT, buff=.3, aligned_edge=UP).move_to(UP*.5)
        lesson = T(r"a bug is kept as a test: the failing input is archived, and a golden pins the fix", 28, GOLD).move_to(DOWN*2.4)
        self.beat("A few more. | A modal weight bug in the two dimensional chip solver. | An optical multiplier in the research studio whose output was flat, now fixed with a residual of about a thousandth. "
                  "| And four circuits on which the comparison against MINSPM failed at some point were archived, so they are run again forever. "
                  "| That is the pattern: every bug becomes a test, so it can never come back silently.",
                  None, FadeIn(more[0]), FadeIn(more[1]), FadeIn(more[2]), FadeIn(lesson))

        # ---------------- 5b
        self.sec("Checking the machine program itself")
        ev = VGroup(*[box(T(s, 24), c, buff=.16) for s, c in [(r"QASM", MUTED), (r"compiler", BLUE_), (r"\texttt{.qpue} events", GOLD), (r"causality check", CORAL), (r"replay", TEAL)]]).arrange(RIGHT, buff=.45).move_to(UP*2.0)
        ea = VGroup(*[Arrow(ev[i].get_right(), ev[i+1].get_left(), buff=.05, color=MUTED) for i in range(4)])
        rules = col(T(r"\textbf{questions of this kind}", 26, GOLD), T(r"no read before its herald has arrived (detector: 4 cycles)", 26), T(r"no phase used before it has settled (3 cycles)", 26),
                    T(r"no switch reused inside its 1-cycle window", 26), T(r"every feed-forward angle depends only on earlier clicks", 26), buff=.3).move_to(DOWN*.6+LEFT*1.0)
        self.beat("Agreeing probabilities are not enough, because the chip never sees probabilities. It sees a stream of timed events. | "
                  "So the compiled event file gets its own two checks. | First a causality check, which walks the events in clock order and asks questions of this kind. "
                  "| Is a read issued before its herald could have arrived, given four cycles of detector delay? Is a phase used before it has settled, three cycles? "
                  "Is a switch reused too soon? Does any feed-forward angle depend on a click from the future? | Then a replay, which throws away the circuit and rebuilds the quantum state from the binary events alone.",
                  None, [FadeIn(ev[:3]), Create(ea[:2])], [Create(ea[2]), FadeIn(ev[3])], FadeIn(rules), [Create(ea[3]), FadeIn(ev[4])])
        nums = VGroup(card("Replay exact", r"177 circuits: the events alone reproduce the result", w=3.7, color=TEAL, hs=26, bs=23),
                      card("Router checked", r"96 circuits routed on the 4x4 grid, same answers", w=3.7, color=BLUE_, hs=26, bs=23),
                      card("16-bit DAC", r"98.93\% of readouts allowed by the FDTD-DAC model, over 250 circuits", w=3.7, color=GOLD, hs=26, bs=23)).arrange(RIGHT, buff=.3, aligned_edge=UP).move_to(DOWN*.6)
        self.beat("In the full corpus run, | the replay matched exactly on one hundred seventy seven circuits, | the four by four router was checked on ninety six, "
                  "| and when every phase is rounded to the sixteen bit DAC grid and pushed through the FDTD tile model, ninety nine percent of readouts stay allowed, over two hundred fifty circuits. "
                  "The remaining one percent is a real modelled cost of finite DAC resolution and imperfect tiles, and it is reported, not hidden.",
                  [FadeOut(rules)], FadeIn(nums[0]), FadeIn(nums[1]), FadeIn(nums[2]))
        tr = T(r"link tries logged: 317869 sequential (std) vs 1113329 parallel guarded boosted", 26, MUTED, w=12).move_to(DOWN*2.9)
        self.beat("The same run also counts the work. | Over the whole corpus the simulator logged about three hundred eighteen thousand link attempts in the plain sequential mode, "
                  "and over a million in the parallel guarded boosted mode, which spends spare tries to finish sooner. Those counts are the raw material for the clock and loss estimates elsewhere in this film.",
                  None, FadeIn(tr))

        # ---------------- 6
        self.sec("What verified means here")
        v = col(T(r"\textbf{verified} = agreement \emph{in simulation}", 36, GOLD),
                T(r"between two simulators (PRAMATRA vs MINSPM), or between a solver and its own golden numbers", 28, w=11),
                T(r"not: agreement with a measured chip; no chip exists and no photon has been detected", 28, CORAL, w=11), buff=.55, edge=ORIGIN).move_to(UP*.4)
        self.beat("Finally, a word you have heard many times in this project: verified. | Here it always means agreement in simulation: | between two simulators, or between a solver and the numbers it produced before. "
                  "| It never means agreement with a measured device, because there is none. Two simulators that agree can still share a wrong physical assumption, "
                  "such as a loss figure or a detector model. Only fabrication and measurement can close that gap.",
                  None, FadeIn(v[0]), FadeIn(v[1]), FadeIn(v[2]))
        tbl = VGroup(*[box(T(s, 24), c, buff=.16) for s, c in [("code correct?", TEAL), ("model faithful?", GOLD), ("device real?", CORAL)]]).arrange(RIGHT, buff=.6).move_to(DOWN*2.6)
        mk = VGroup(T(r"tests, mutations, MINSPM", 20, TEAL).next_to(tbl[0], DOWN, .15), T(r"FDTD, MEEP, V\&V", 20, GOLD).next_to(tbl[1], DOWN, .15), T(r"not yet", 20, CORAL).next_to(tbl[2], DOWN, .15))
        self.beat("So think of three levels. | Is the code correct? That is what tests, mutations and cross-checks address. | Is the model faithful to physics? That is the job of the FDTD and independent solver checks of part five. "
                  "| Is the device real? Not yet. The first two levels can be pushed as far as we like from a desk. The third needs a foundry run, a cryostat or a room temperature bench, and a lot of patience, and that is where the honest uncertainty in this project lives.", None, [FadeIn(tbl[0]), FadeIn(mk[0])], [FadeIn(tbl[1]), FadeIn(mk[1])], [FadeIn(tbl[2]), FadeIn(mk[2])])

        self.closing("To sum up part eleven.| Three rules: test before every commit, change goldens only on purpose, and plant mutants the tests must kill.| "
                     "The photonic model agrees with an independent simulator on two hundred eighty four of three hundred forty eight files, with no disagreements, up to five hundred qubits.| "
                     "The checks found real bugs, from a chip with gain to a decoder that ran out of memory, and each is now a test.| "
                     "And verified means verified in simulation. The device is still to be built.",
                     r"Test every commit; goldens change on purpose; mutants must die",
                     r"284 AGREE, 0 DIFFER on 348 files, up to 500 qubits",
                     r"Real bugs found, each now kept as a test",
                     r"``Verified'' means in simulation; no device exists yet")
