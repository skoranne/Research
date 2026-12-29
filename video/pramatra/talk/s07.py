from common import *

def code(lines, size=26, color=INK):
    return VGroup(*[T(r"\texttt{%s}" % l, size, color) for l in lines]).arrange(DOWN, aligned_edge=LEFT, buff=.14)

class S07(Talk):
    num, title, sub = 7, "Compiler and transpiler", "from OpenQASM to phases on a 4$\\times$4 grid"

    def construct(self):
        self.opening("Part seven follows a program on its way down: from a text file in OpenQASM, through a six-pass optimiser, a router, and native lowering, to sixteen-bit numbers that set the phase shifters on the chip.")

        # 1 ---------------------------------------------------------------
        self.sec("The pipeline")
        st = [("OpenQASM 2.0", "front end", MUTED), ("6 passes", "transpiler", GOLD), ("SABRE", r"4$\times$4 router", BLUE_), ("native", "CZ + H$\\cdot$Z($\\alpha$)", TEAL), ("schedule", "min width", VIO), ("16-bit", "DAC words", LIME)]
        bx = [box(col(T(r"\textbf{%s}" % a, 24, c), T(b, 20, MUTED), buff=.1, edge=ORIGIN), c, buff=.18) for a, b, c in st]
        g = VGroup(*bx).arrange(RIGHT, buff=.42).move_to(UP*1.6)
        if g.width > 13.4: g.scale_to_fit_width(13.4)
        ar = VGroup(*[Arrow(bx[i].get_right(), bx[i+1].get_left(), buff=.04, color=MUTED, stroke_width=3, max_tip_length_to_length_ratio=.4) for i in range(5)])
        self.beat("The compiler has six stages. | First, a front end reads OpenQASM two and lowers it to a basic gate set. | Second, a transpiler of six passes shrinks the circuit while keeping the quantum state exactly the same. | "
                  "Third, a router places the logical qubits on the four by four grid. | Fourth, native lowering rewrites every gate as the two things the hardware can do: a fusion link that makes a controlled-Z, and the one-qubit step H times Z of alpha. | "
                  "Fifth, a scheduler packs those into the fewest lanes, | and sixth, each phase becomes a sixteen-bit word for a digital-to-analogue converter.",
                  None, FadeIn(bx[0]), [GrowArrow(ar[0]), FadeIn(bx[1])], [GrowArrow(ar[1]), FadeIn(bx[2])], [GrowArrow(ar[2]), FadeIn(bx[3])], [GrowArrow(ar[3]), FadeIn(bx[4])], [GrowArrow(ar[4]), FadeIn(bx[5])])
        q = box(code(["OPENQASM 2.0;", "include \"qelib1.inc\";", "qreg q[2]; creg c[2];", "h q[0];", "cx q[0],q[1];", "measure q -> c;"], 24), MUTED).move_to(LEFT*3.5+DOWN*1.8)
        nat = M(r"\mathrm{CNOT}=(I\otimes H)\,\mathrm{CZ}\,(I\otimes H)", size=34).move_to(RIGHT*3.3+DOWN*1.4)
        n2 = T(r"$H\cdot Z(\alpha)$: any 1-qubit unitary in $\le 2$ steps", 26, TEAL).next_to(nat, DOWN, .35)
        self.beat("Take the smallest interesting program: a Bell pair. One Hadamard, one CNOT, two measurements. | "
                  "The CNOT is not native. It becomes a controlled-Z sandwiched between Hadamards on the target, | and any single-qubit gate needs at most two of the native H Z alpha steps, each of which teleports the qubit onto a fresh photon.",
                  q, nat, n2)

        # 2 ---------------------------------------------------------------
        self.sec("Six passes that never change the answer")
        ps = [("1", "macro expansion", r"swap, cswap, ccz into cx/ccx"), ("2", "reachable set", r"track the basis states that can occur ($\le 4096$)"),
              ("3", "Margolus Toffoli", r"3-CNOT relative-phase ccx when the target is known 0"), ("4", "cancel and merge", r"inverse pairs, fused diagonal phases"),
              ("5", "MITM CNOT synthesis", r"provably shortest cx run on $\le 6$ qubits"), ("6", "dead-gate removal", r"strip gates that feed no measurement")]
        rows = VGroup(*[VGroup(T(r"\textbf{%s}" % n, 28, GOLD), T(r"\textbf{%s}" % a, 26), T(b, 24, MUTED)).arrange(RIGHT, buff=.35) for n, a, b in ps])
        for r in rows: r[2].next_to(r[0], RIGHT, 4.1)
        rows.arrange(DOWN, aligned_edge=LEFT, buff=.32).move_to(DOWN*.2)
        self.beat("The transpiler repeats six passes until nothing changes. | The first expands big macros like swap and controlled-swap. | "
                  "The second is the clever one: starting from all zeros, it tracks exactly which basis states can appear, as long as there are at most four thousand and ninety-six of them. | "
                  "Knowing that a target is always zero lets the third pass replace a Toffoli by Margolus's three-CNOT version. | "
                  "The fourth cancels inverse pairs and merges phases. | The fifth searches from both ends for the provably shortest sequence of CNOTs on up to six qubits. | And the sixth deletes gates whose output nobody measures.",
                  None, *[FadeIn(r, shift=RIGHT*.2) for r in rows])
        self.wipe()
        st0 = [r"\{00\}", r"\{00,\,10\}", r"\{00,\,11\}"]; ops = ["start", r"\texttt{h q[0]}", r"\texttt{cx q[0],q[1]}"]
        R = VGroup(*[VGroup(T(o, 28, MUTED), M(s_, size=40, color=GOLD)).arrange(DOWN, buff=.3) for o, s_ in zip(ops, st0)]).arrange(RIGHT, buff=1.6).move_to(UP*1.0)
        A = VGroup(*[Arrow(R[i].get_right(), R[i+1].get_left(), buff=.15, color=MUTED) for i in range(2)])
        rn = card("Why it is safe", r"the set is exact, never sampled; the pass gives up as soon as it would exceed 4096 states or meet a rotation it cannot follow", 11, TEAL, 28, 26).move_to(DOWN*2.0)
        self.beat("Let us watch pass two on the Bell circuit. Before any gate, the only possible basis state is zero zero. | "
                  "The Hadamard branches it: now zero zero or one zero can occur. | The CNOT maps those to zero zero and one one. | "
                  "The pass knows, exactly, which states can carry amplitude. When it knows that a qubit is always zero, controls on it vanish and Toffolis become cheaper. | It never guesses: if the set grows past four thousand ninety-six, or a rotation makes it unknowable, it stops tracking.",
                  FadeIn(R[0]), [GrowArrow(A[0]), FadeIn(R[1])], [GrowArrow(A[1]), FadeIn(R[2])], None, rn)
        self.wipe()
        lab = ["two-qubit gates", "links", "clock cycles"]; a = [44, 125, 925]; b = [5, 14, 133]
        F = VGroup()
        for i, (l, x, y) in enumerate(zip(lab, a, b)):
            top = Rectangle(width=3.2, height=.5, fill_color=MUTED, fill_opacity=.5, stroke_width=0)
            bot = Rectangle(width=3.2*y/x, height=.5, fill_color=GOLD, fill_opacity=1, stroke_width=0)
            F.add(VGroup(T(l, 26, MUTED), VGroup(top, T(str(x), 26).next_to(top, RIGHT, .2)), VGroup(bot, T(str(y), 26, GOLD).next_to(bot, RIGHT, .2))).arrange(DOWN, buff=.2, aligned_edge=LEFT))
        F.arrange(RIGHT, buff=.9).move_to(UP*.8)
        self.beat("What does that buy? On the Shor-fifteen demonstrator, | the two-qubit gates fall from forty-four to five, | the fusion links from a hundred twenty-five to fourteen, | and the clock cycles from nine hundred twenty-five to one hundred thirty-three. | "
                  "The largest change in any readout probability is one point seven times ten to the minus sixteen: rounding error, nothing more.",
                  None, F[0], F[1], F[2], T(r"largest change in any readout probability: $1.7\times10^{-16}$", 30, TEAL).move_to(DOWN*2))
        self.beat("A caution we will repeat in part ten: this Shor-fifteen circuit is built over the cyclic subgroup that is already known, the construction of Smolin and colleagues from twenty thirteen. "
                  "So a dramatic reduction here partly reflects that the circuit already encodes the answer. On Shor-twenty-one, the reduction is forty-eight to twenty two-qubit gates.",
                  card("CLAIM-CHECK", r"Shor-15/21 compile modular exponentiation over the known subgroup (Smolin 2013): the circuit encodes the answer", 11, CORAL, 28, 28).move_to(DOWN*3.0))

        self.wipe()
        s21 = VGroup(*[T(x, 32) for x in (r"Shor-21: two-qubit gates $48\to20$", r"links $134\to60$", r"cycles $1020\to489$", r"largest probability change $7.2\times10^{-16}$")]).arrange(DOWN, buff=.4, aligned_edge=LEFT).move_to(LEFT*2+UP*.3)
        self.beat("On Shor-twenty-one the circuit shrinks less dramatically, but still more than half: | two-qubit gates from forty-eight to twenty, | links from a hundred thirty-four to sixty, | cycles from ten twenty to four eighty-nine, | and again the probabilities move only at the level of rounding error.",
                  None, *[FadeIn(x, shift=RIGHT*.2) for x in s21])

        # 3 ---------------------------------------------------------------
        self.sec(r"Routing on the 4$\times$4 grid")
        ch = chip(4, 4, s=1.1).move_to(LEFT*3.5+DOWN*.3)
        self.beat("Now the router. The chip is a four by four grid of sixteen sites, with twenty-four link tiles between nearest neighbours. | A fusion can only join neighbours, so a gate between distant qubits needs SWAPs to bring them together.",
                  ch, None)
        path = [(0, 0), (0, 1), (1, 1), (2, 1), (2, 2), (3, 2), (3, 3)]
        tok = Dot(ch.at((0, 0)), .2, color=GOLD)
        self.beat("Watch a qubit at one corner that must meet a partner at the opposite corner. | It hops, one swap at a time, along a chain of link tiles. | Each swap is three more two-qubit gates, and each costs photons.",
                  [FadeIn(tok), *ch.fill((3, 3), CORAL)], RT(3, Succession(*[tok.animate.move_to(ch.at(p)) for p in path[1:-1]])), ch.hot(list(zip(path[:-1], path[1:]))))
        rb = bars([8, 3, 0], ["greedy", "SABRE", "OCS"], w=4.2, h=2.6, color=BLUE_, fs=24, fmt="%d").move_to(RIGHT*3.5+DOWN*.6)
        rh = T(r"SWAPs on Shor-21", 28, BLUE_).next_to(rb, UP, .4)
        self.beat("A greedy router, which always takes the move that helps the next gate, needed eight SWAPs on Shor-twenty-one. | "
                  "SABRE looks ahead at a window of future gates and scores each candidate swap against all of them; it needs three. | "
                  "And with an on-chip Benes optical switch, any site can reach any other directly: zero swaps, for one hundred twenty-eight thousandths of a decibel of switch loss.",
                  RT(2, FadeIn(rh), FadeIn(rb[0])), FadeIn(rb[1]), FadeIn(rb[2]))
        self.beat("Routing matters more than it looks. In an earlier run of a small phase-estimation circuit, the greedy router left only three of twelve hundred runs alive, because every extra swap is another chance to lose a photon.",
                  None)

        # 4 ---------------------------------------------------------------
        self.sec("Lowering to phases and 16-bit words")
        dac = M(r"\mathrm{DAC}=\mathrm{round}\!\left(\frac{\theta \bmod 2\pi}{2\pi}\cdot 65536\right)\bmod 65536", size=38).move_to(UP*1.3)
        stp = T(r"step size $2\pi/65536\approx 9.6\times10^{-5}$ rad", 30, MUTED).next_to(dac, DOWN, .4)
        dial = VGroup(Circle(1.2, color=MUTED, stroke_width=3), *[Line(UP*1.05, UP*1.2, color=MUTED, stroke_width=2).rotate(k*PI/8, about_point=ORIGIN) for k in range(16)]).move_to(DOWN*1.9+LEFT*3)
        hand = Line(dial[0].get_center(), dial[0].get_center()+UP*1.1, color=GOLD, stroke_width=5)
        word = T(r"\texttt{0x6000} \ $\leftrightarrow\ \theta=3\pi/4$", 32, GOLD).move_to(DOWN*1.9+RIGHT*2.6)
        self.beat("At the bottom of the stack every operation is a phase. | A phase theta becomes a sixteen-bit word: theta modulo two pi, as a fraction of the circle, times sixty-five thousand five hundred thirty-six. | "
                  "So the finest step is about a ten-thousandth of a radian. | Here the dial turns to three pi over four, | which is the word six zero zero zero in hexadecimal.",
                  None, dac, stp, [Create(dial), Create(hand)], [Rotate(hand, -3*PI/4, about_point=dial[0].get_center()), FadeIn(word)])
        self.beat("The scheduler then lays these words onto lanes and clock cycles, using as few lanes as it can. Part eight follows those words into the controller.", None)

        # 4b --------------------------------------------------------------
        self.sec("Native lowering: links and teleported steps")
        ch2 = chip(1, 2, s=3.0).move_to(UP*1.6+LEFT*3.4)
        ln = T(r"CZ link tile: heralded, 50\% unboosted, 75\% Grice-boosted", 28, BLUE_).move_to(UP*.2+LEFT*1.2)
        steps = VGroup(*[box(M(r"H\,Z(\alpha_%d)" % k, size=34), TEAL) for k in (1, 2)]).arrange(RIGHT, buff=1.4).move_to(DOWN*1.5+LEFT*2)
        sa = Arrow(steps[0].get_right(), steps[1].get_left(), color=MUTED, buff=.1)
        ph = Dot(steps[0].get_left()+LEFT*1.2, .14, color=GOLD)
        tx = T(r"each step moves the qubit onto a fresh photon", 26, MUTED).next_to(steps, DOWN, .4)
        self.beat("Native lowering is where the photonic nature shows. A two-qubit gate becomes a link: two photons enter a link tile, and the detectors herald whether the controlled-Z happened. | "
                  "Without help it works half the time; with the Grice boost, three times in four. When it fails, the scheduler tries again on fresh photons. | "
                  "A one-qubit gate becomes one or two H Z alpha steps. | In each step the qubit is measured at an angle and reappears on a new photon, | so the state walks along a chain of photons, rotated a little at each hop.",
                  ch2, ln, [FadeIn(steps), GrowArrow(sa)], FadeIn(ph), RT(2.5, Succession(ph.animate.move_to(steps[0]), ph.animate.move_to(steps[1]), ph.animate.move_to(steps[1].get_right()+RIGHT*1.2)), FadeIn(tx)))

        # 5 ---------------------------------------------------------------
        self.sec("Regression against MINSPM")
        self.wipe()
        ag = bars([284, 0, 64], ["AGREE", "DIFFER", "skipped"], w=5, h=3, color=LIME, fs=26, fmt="%d").move_to(LEFT*3.3+DOWN*.5)
        ah = T(r"348 QASM files", 28, LIME).next_to(ag, UP, .4)
        dt = card("Full corpus", r"up to 500 qubits and 20806 links. Worst probability deviation $2.64\times10^{-13}$ (standard), $1.37\times10^{-12}$ (boosted)", 5.6, TEAL, 28, 26).move_to(RIGHT*3.5+UP*1.2)
        fz = card("Fuzzing and planted bugs", r"60/60 random circuits agree; 37/37 planted single-gate bugs detected", 5.6, GOLD, 28, 26).move_to(RIGHT*3.5+DOWN*1.4)
        self.beat("How do we know the compiler is right? Every compiled circuit is run on an independent simulator, MINSPM, and the output distributions are compared. | "
                  "The full corpus is three hundred forty-eight QASM files. Two hundred eighty-four agree, zero differ, and sixty-four are skipped, for example because they are QASM three or too long. | "
                  "The agreeing set reaches five hundred qubits and twenty thousand links, and the worst deviation is around ten to the minus thirteen. | "
                  "Random fuzzing agrees on sixty of sixty circuits, and thirty-seven of thirty-seven deliberately planted bugs were caught, so the comparison is sensitive enough to notice a single wrong gate.",
                  None, RT(2, FadeIn(ag), FadeIn(ah)), dt, fz)
        self.wipe()
        cn = ["bell", "qft3", r"shor15 raw", r"shor15 opt", "grover5", "bv100", "adder32"]; lk = [2, 29, 125, 14, 959, 177, 1475]
        lb = bars([math.log10(v) for v in lk], cn, w=8, h=2.8, color=BLUE_, fs=20, fmt="%.1f").move_to(LEFT*2.3+DOWN*.6)
        for b, v in zip(lb, lk): b[2].become(T(str(v), 20).next_to(b[0], UP, .1))
        lh = T(r"links per circuit (log scale): all AGREE", 26, BLUE_).next_to(lb, UP, .4)
        rr = card("Also checked", r".qpue causality + replay: 177 circuits. 4$\times$4 router: 96 circuits. 16-bit DAC readout allowed: 98.93\% over 250", 3.2, GOLD, 26, 24).move_to(RIGHT*4.7+DOWN*.2)
        self.beat("The named benchmark set spans a wide range: from a Bell pair with two links, through the quantum Fourier transform and Grover search, | to Bernstein-Vazirani on a hundred and one qubits and a thirty-two bit adder with fourteen hundred seventy-five links. All eighteen named circuits agree. | "
                  "Beyond the outputs, the event files were checked for causality and replayed for a hundred seventy-seven circuits, the router was verified on ninety-six, and with FDTD tiles driven by sixteen-bit phase words the allowed-readout rate was ninety-eight point nine percent over two hundred fifty circuits.",
                  RT(2, FadeIn(lb), FadeIn(lh)), None, rr)
        self.wipe()
        sk = bars([15, 17, 10, 22], ["QASM 3", "refused", "entangled", "too long"], w=6, h=2.8, color=CORAL, fs=22, fmt="%d").move_to(LEFT*3+DOWN*.5)
        skh = T(r"the 64 skipped files, by reason", 26, CORAL).next_to(sk, UP, .4)
        cps = VGroup(*[T(x, 24) for x in (r"qasmbench: 148 of 185 agree", r"quest\_gen: 88 of 98", r"minspm\_qae: 14 of 30", r"studio jobs: 12 of 12", r"examples: 9 of 9")]).arrange(DOWN, aligned_edge=LEFT, buff=.25)
        cb = box(col(T(r"\textbf{by corpus}", 26, GOLD), cps, buff=.3), GOLD).move_to(RIGHT*4.2+DOWN*.2)
        self.beat("It is worth looking at what was skipped, because skipped is not the same as passed. | Fifteen files are QASM three, which the front end does not read. Seventeen were refused by the front end. | "
                  "Ten are too entangled for the exact reference simulation, and twenty-two too long. | "
                  "By corpus, the public QASMBench set agrees on a hundred forty-eight of a hundred eighty-five, and the rest are skips, not disagreements. The PRAMATRA examples and studio jobs agree on every file.",
                  None, RT(2, FadeIn(skh), FadeIn(sk[0]), FadeIn(sk[1])), RT(2, FadeIn(sk[2]), FadeIn(sk[3])), cb)
        self.beat("Note what this proves. It shows the compiler and the PRAMATRA simulator agree with another simulator. It does not show anything about a physical chip, | which is where the remaining parts of the film keep pointing.",
                  None, None)

        self.closing("To remember from part seven. | Six exact passes cut Shor-fifteen from forty-four two-qubit gates to five. | "
                     "SABRE routing needs three swaps on Shor-twenty-one where greedy needs eight, and an optical switch needs none. | Every phase becomes a sixteen-bit DAC word. | "
                     "And two hundred eighty-four of three hundred forty-eight circuits agree with MINSPM, with none differing.",
                     r"6 exact passes: Shor-15 two-qubit gates $44\to5$, cycles $925\to133$",
                     r"routing Shor-21: greedy 8 SWAPs, SABRE 3, OCS 0",
                     r"phase $\to$ 16-bit word, step $2\pi/65536$",
                     r"MINSPM regression: 284 agree, 0 differ, 64 skipped (simulation vs simulation)")
