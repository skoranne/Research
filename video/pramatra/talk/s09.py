from common import *

def shot(name, h=None, w=None):
    im = ImageMobject(os.path.join(DATA, name)); im.set_resampling_algorithm(RESAMPLING_ALGORITHMS["bilinear"])
    if h: im.height = h
    if w: im.width = w
    if h and im.height > h: im.height = h
    return im
def at(im, fx, fy): return im.get_corner(UL) + RIGHT*fx*im.width + DOWN*fy*im.height
def hl(im, x0, y0, x1, y1, c=GOLD, w=4):
    a, b = at(im, x0, y0), at(im, x1, y1)
    return RoundedRectangle(corner_radius=.08, width=abs(b[0]-a[0]), height=abs(b[1]-a[1]), stroke_color=c, stroke_width=w).move_to((a+b)/2)
def frame(im, c=MUTED):
    return SurroundingRectangle(im, buff=.04, color=c, stroke_width=1.5, corner_radius=.05)
def note(head, body, c=GOLD, w=3.7): return card(head, body, w=w, color=c, hs=26, bs=24)

class S09(Talk):
    num, title, sub = 9, "The QASM IDE", "a live web studio for the 4x4 photonic chip"
    def construct(self):
        self.opening("Part nine. So far we have built the machine piece by piece: the photons, the tiles, the chip, the compiler and the clock. "
                     "Now we sit down at the keyboard. This part is a guided tour of the PRAMATRA studio, a web page that lets you write a quantum program "
                     "and watch it travel all the way down to light on the chip.")

        # ---------------- 1
        self.sec("One page, the whole stack")
        im = shot("p09_studio.png", h=6.0).move_to(LEFT*2.35+DOWN*.35); fr = frame(im)
        n1 = note("Editor", r"OpenQASM 2.0, presets, compile options", BLUE_).move_to(RIGHT*4.75+UP*1.7)
        n2 = note("Animator", r"the 4x4 die, cycle by cycle", TEAL).move_to(RIGHT*4.75+DOWN*.2)
        n3 = note("Control bus", r"every event the controller emits", CORAL).move_to(RIGHT*4.75+DOWN*2.1)
        self.beat("The studio runs locally, served by a small Julia web server, and it is one long page. | "
                  "The interactive part is what you see here. | On the left is an editor for OpenQASM two point oh, the plain text language most quantum tools can export. "
                  "Above it sit preset buttons and a handful of options. | On the right is a live animator: a drawing of the four by four die, sixteen sites with their link tiles between them, "
                  "which replays the compiled program one clock cycle at a time. | Underneath runs a control bus, a strip chart of every event the controller sends to the chip.",
                  [FadeIn(im), Create(fr)], [Create(hl(im, .005, .1, .335, .99, BLUE_)), FadeIn(n1)],
                  None, [Create(hl(im, .34, .3, .985, .79, TEAL)), FadeIn(n2)], [Create(hl(im, .34, .80, .985, .985, CORAL)), FadeIn(n3)])
        b = note("Read-only, local", r"The page talks to the Julia server through a token-guarded JSON API: compile, audit, examples, scale-out, QEC, ASIC build.", GOLD, w=5.2).move_to(RIGHT*3.9+DOWN*.2)
        self.beat("It is worth saying what is behind the page. | The browser does not do the physics. Each button sends a request to the Julia server, which runs the same compiler, "
                  "router and tile models that produced every number in this film, and sends back plain JSON. | The page then draws that JSON. Nothing in the studio is a canned movie: "
                  "change one character of the program and every stage is recomputed.",
                  None, [FadeOut(n1), FadeOut(n2), FadeOut(n3), FadeIn(b)], None)

        # ---------------- 2
        self.sec("Writing a program")
        ed = shot("p09_editor.png", h=4.9).move_to(LEFT*3.5+DOWN*.4); fe = frame(ed)
        pres = ["Bell pair", "4-qubit GHZ star", "Teleportation", "2-qubit Grover", r"[[4,2,2]] code", r"Steane [[7,1,3]] round", "4-bit phase estimation", r"Shor's algorithm"]
        pl = col(*[box(T(p, 24), PAL[i % 6], buff=.12) for i, p in enumerate(pres)], buff=.14).move_to(RIGHT*3.4+DOWN*.3)
        self.beat("You can type a program from scratch, | but most people start from a preset. | There are eight: a Bell pair, a four qubit GHZ star, teleportation, "
                  "a two qubit Grover search, the four two two error detecting code, a Steane round, four bit phase estimation, and Shor's algorithm. | "
                  "We will follow the last one, because it touches every part of the machine.",
                  [FadeIn(ed), Create(fe)], None, LaggedStart(*[FadeIn(p, shift=LEFT*.2) for p in pl], lag_ratio=.15), pl[-1][0].animate.set_stroke(GOLD, 6))
        self.play(FadeOut(pl), run_time=.5)
        code = col(*[T(r"\texttt{%s}" % s, 24, c) for s, c in [
            ("qreg q[1]; qreg y[4];", BLUE_), ("x y[0];", INK), ("h q[0];  ...  measure q[0] -> c0[0];", INK),
            ("reset q[0];", GOLD), ("if(c0==1) ...", CORAL)]], buff=.25).move_to(RIGHT*3.3+UP*.9)
        c2 = note("Semi-classical Shor", r"one control qubit, measured, reset and reused; later phases depend on earlier clicks", CORAL, w=5.0).move_to(RIGHT*3.4+DOWN*2.0)
        self.beat("This preset is the semi-classical version of Shor for fifteen, with base seven. | It uses one control qubit and a four qubit work register. "
                  "The control qubit is measured, | reset, | and used again, | and later rotations are conditioned on earlier results. "
                  "That is feed-forward, and it is exactly what a photonic machine with a Pauli frame is good at.",
                  None, LaggedStart(*[FadeIn(c) for c in code[:3]], lag_ratio=.3), code[2].animate.set_color(GOLD), FadeIn(code[3]), [FadeIn(code[4]), FadeIn(c2)])
        opts = col(T(r"\textbf{Options next to the editor}", 26, GOLD), T(r"topology: 4x4 grid, or PG-OCS", 24), T(r"fusion: direct 50\%, or boosted 75\%", 24),
                   T(r"DAC phase grid: 65536 steps", 24), T(r"shots, injected loss, seed", 24), T(r"transpiler on or off", 24), buff=.22).move_to(RIGHT*3.4+DOWN*.2)
        self.beat("Below the editor are the knobs. | You choose the interconnect, either the nearest neighbour grid or the optical switch. "
                  "You choose the fusion mode, plain fifty percent links or Grice boosted links. | You set the phase grid of the digital to analog converters, "
                  "the number of shots, how much photon loss to inject, the random seed, | and whether the PRAMATRA transpiler runs at all. "
                  "Turning the transpiler off is a good lesson: the same program needs many more links.",
                  [FadeOut(code), FadeOut(c2)], FadeIn(opts), None, None)

        # ---------------- 3
        self.sec("Compile, stage by stage")
        names = ["QASM parse", "Transpiler", r"4x4 route", "MBQC gates", "PIC control", r"Run \& loss", "QEC decode"]
        vals = [r"5q, 24 ops", r"44$\to$5 2Q", r"2 SWAP", r"11 CZ, 39 U", r"270 ev, 189c", r"word 000", "interactive"]
        tabs = VGroup(*[box(col(T(r"\textbf{%d}" % (i+1), 22, GOLD), T(n, 20), T(v, 18, MUTED), buff=.08, edge=ORIGIN), PAL[i], buff=.12) for i, (n, v) in enumerate(zip(names, vals))])
        for t in tabs: t[0].stretch_to_fit_width(1.75)
        tabs.arrange(RIGHT, buff=.12).move_to(UP*1.9)
        arrows = VGroup(*[Arrow(tabs[i].get_right(), tabs[i+1].get_left(), buff=0, color=MUTED, stroke_width=2, max_tip_length_to_length_ratio=.5) for i in range(6)])
        cap = T(r"Press \emph{Run}: about 7.8 s of compile on the server, then 256 shots", 28, MUTED).move_to(DOWN*1.2)
        self.beat("Press run, and the server compiles the program in seven stages. The page shows them as tabs, | and each tab carries a one line summary. "
                  "Read along the row: | five qubits and twenty four operations are parsed, | the transpiler cuts forty four two qubit gates to five, | the router needs two swaps, "
                  "| the gates become eleven heralded CZ links and thirty nine single qubit steps, | and the controller program has two hundred seventy events in one hundred eighty nine cycles. "
                  "| On this machine the whole compile took under eight seconds.",
                  None, LaggedStart(*[FadeIn(t, shift=UP*.2) for t in tabs], lag_ratio=.12), tabs[0][0].animate.set_stroke(GOLD, 5),
                  tabs[1][0].animate.set_stroke(GOLD, 5), tabs[2][0].animate.set_stroke(GOLD, 5), tabs[3][0].animate.set_stroke(GOLD, 5),
                  tabs[4][0].animate.set_stroke(GOLD, 5), FadeIn(cap))
        self.wipe()
        s2 = shot("p09_stage2.png", w=12.6).move_to(DOWN*.55); f2 = frame(s2)
        self.beat("Click the transpiler tab. | On the left is the list of passes it ran: macro decomposition, reachable state simplification, the Margolus Toffoli, "
                  "cancelling inverse pairs, resynthesis of small CNOT blocks, and removing gates after the last measurement. | On the right is the program it produced, "
                  "still ordinary OpenQASM, so you can paste it into any other simulator and check it. | Up top, the summary line: forty four links down to five, an eighty nine percent cut.",
                  [FadeIn(s2), Create(f2)], Create(hl(s2, .01, .32, .5, .78, BLUE_)), Create(hl(s2, .5, .33, .99, .99, TEAL)), Create(hl(s2, .0, .26, .42, .33, GOLD)))
        self.wipe()
        s3 = shot("p09_stage3.png", w=12.6).move_to(DOWN*.5); f3 = frame(s3)
        self.beat("The routing tab shows where each logical qubit lands on the die. | The control qubit sits on inner site five, the work qubits around it. "
                  "| Below is the swap log: two swaps were inserted to bring partners next to each other. | On the right, each link the program uses, and how often. "
                  "All of them are local nearest neighbour edges, so no photon has to leave the chip through a seam.",
                  [FadeIn(s3), Create(f3)], Create(hl(s3, .005, .2, .26, .75, TEAL)), Create(hl(s3, .005, .77, .5, .99, CORAL)), Create(hl(s3, .5, .2, .99, .56, BLUE_)))
        self.wipe()
        s5 = shot("p09_stage5.png", w=12.6).move_to(DOWN*.5); f5 = frame(s5)
        self.beat("The control tab is the actual machine program: | one row per event, with the cycle, the event type, the site, the tile, and the sixteen bit DAC word that sets each phase shifter. "
                  "| Two badges matter. The causality check passes with no rule broken, and the event replay is exact: | replaying these binary events alone reproduces the simulated result. "
                  "This table is what would be streamed to the FPGA, and you can download it as a dot Q P U E binary or as text.",
                  [FadeIn(s5), Create(f5)], Create(hl(s5, .0, .33, .99, .99, TEAL)), Create(hl(s5, .6, .27, .99, .36, GOLD)), Create(hl(s5, .72, .02, .99, .1, BLUE_)))

        # ---------------- 4
        self.sec("Watching the chip")
        ch = shot("p09_chip.png", h=5.8).move_to(LEFT*2.2+DOWN*.4); fc = frame(ch)
        t1 = note("Sites", r"live lane, resource node, photon count, DAC word", TEAL, w=3.6).move_to(RIGHT*5.0+UP*1.8)
        t2 = note("Read tile", r"phase dial and the detector bank", VIO, w=3.6).move_to(RIGHT*5.0+DOWN*.3)
        t3 = note("Register", r"classical bits fed forward", GOLD, w=3.6).move_to(RIGHT*5.0+DOWN*2.3)
        self.beat("Now the fun part. | The animator draws the die as sixteen boxes. An idle site is grey. | When the controller injects a resource node, the site lights up "
                  "and shows which logical qubit it carries, the node number and how many photons it has used so far. "
                  "| Between sites, a diamond marks each link tile; it turns teal when a CZ link heralds success. "
                  "| On the right is the read tile: a dial that shows the measurement angle the sixteen bit DAC has set for the next read, | "
                  "and below it the single photon detectors, which flash when they click. | Along the bottom, the classical register fills in bit by bit.",
                  [FadeIn(ch), Create(fc)], None, [Create(hl(ch, .06, .15, .36, .44, TEAL)), FadeIn(t1)], Create(hl(ch, .17, .25, .25, .37, GOLD)),
                  [Create(hl(ch, .74, .09, .96, .32, VIO)), FadeIn(t2)], Create(hl(ch, .74, .32, .96, .45, VIO)), [Create(hl(ch, .04, .87, .97, .95, GOLD)), FadeIn(t3)])
        self.wipe()
        wv = shot("p09_wave.png", w=12.4).move_to(UP*.6); fw = frame(wv)
        lab = VGroup(*[T(s, 24, c) for s, c in [("node injection", BLUE_), ("CZ links and seam", TEAL), ("DAC settings and reads", VIO), ("bits and QEC", CORAL)]])
        cur = Line(at(wv, .14, .22), at(wv, .14, .99), color=GOLD, stroke_width=4)
        tl = T(r"one tick = one 1 ns cycle of the controller", 28, MUTED).move_to(DOWN*2.5)
        self.beat("The control bus is the same program seen as a timeline. | Four lanes: node injection, CZ links, DAC settings and reads, and the classical bits. "
                  "| A cursor sweeps across as the animation plays, | so you can see the rhythm of a one way machine: a burst of new nodes, links that try and herald, "
                  "then a read whose angle depends on clicks that came a few cycles earlier.",
                  [FadeIn(wv), Create(fw)], None, [Create(cur), FadeIn(tl)], RT(5, cur.animate.move_to(at(wv, .96, .6))))
        self.wipe()
        steps = ["Init / register", "Process / gates", "Readout / SNSPD", "QEC / recover"]
        ph = VGroup(*[box(T(s, 26), PAL[i], buff=.2) for i, s in enumerate(steps)]).arrange(RIGHT, buff=.45).move_to(UP*1.2)
        ar = VGroup(*[Arrow(ph[i].get_right(), ph[i+1].get_left(), buff=.05, color=MUTED) for i in range(3)])
        ctl = T(r"step $\cdot$ play $\cdot$ scrub $\cdot$ speed", 30, GOLD).move_to(DOWN*.6)
        tip = T(r"click a row of the control table and the animator jumps to that cycle", 28, MUTED).move_to(DOWN*1.8)
        self.beat("Above the chip a phase stepper names the four phases of each round: | initialise the register, process the gates, read out with the detectors, "
                  "and recover with the Pauli frame. | You can step one cycle at a time, play, scrub, or change the speed, | "
                  "and every row of the control table is a link: click it and the animator jumps to that cycle. "
                  "This is how you debug a program on this machine: you find the event that went wrong and watch the chip around it.",
                  None, [LaggedStart(*[FadeIn(p) for p in ph], lag_ratio=.2), Create(ar)], FadeIn(ctl), FadeIn(tip))

        # ---------------- 5
        self.sec("Results, loss and the audit")
        s6 = shot("p09_stage6.png", w=12.6).move_to(UP*.5); f6 = frame(s6)
        r1 = T(r"Shor-15 preset, no injected loss: 256 of 256 shots kept, four outcomes at about 25\% each", 26, w=12).move_to(DOWN*2.6)
        self.beat("The run tab shows the outcome of the shots. | With no injected loss, all two hundred fifty six shots were kept, | and the register shows four outcomes, each close to a quarter. "
                  "That is the pattern Shor for fifteen should give, and part ten explains why. | Next to it, the single photon loss budget for four hardware tiers, from today's published parts "
                  "to the cheap benchtop path. Note how far apart they are: about twelve percent per link photon with today's published parts, six and a half for the best second generation design, and sixty five percent on the benchtop.",
                  [FadeIn(s6), Create(f6)], Create(hl(s6, .0, .4, .25, .49, TEAL)), [Create(hl(s6, .0, .49, .43, .76, GOLD)), FadeIn(r1)], Create(hl(s6, .5, .44, .99, .97, CORAL)))
        self.wipe()
        lo = col(T(r"\textbf{Turn up the loss knob}", 30, GOLD), T(r"injected loss 0\% $\to$ 1\% $\to$ 5\%", 28), T(r"kept shots fall; the page keeps only heralded, complete runs", 26, MUTED, w=6), buff=.3).move_to(LEFT*3.4+UP*.4)
        kb = bars([97.1, 55.2, 19.8, 4.4, 0.0], ["0\\%", "1\\%", "3\\%", "5\\%", "10\\%"], w=5.4, h=3.0, color=CORAL, fmt="%.1f", vmax=100).move_to(RIGHT*3.3+DOWN*.2)
        kc = T(r"Shor-15, 800 runs, v1 FDTD tiles: kept \%", 24, MUTED).next_to(kb, UP, .35)
        self.beat("The most instructive knob is the injected loss. | Every photon that is lost breaks a link or a read, and a run with a missing photon is thrown away. "
                  "| Here is what the full regression run gives for this same Shor program over eight hundred runs: | ninety seven percent kept with ideal tiles, | fifty five at one percent loss, "
                  "twenty at three, four at five, and none at ten. You can reproduce the trend in the studio in a few seconds.",
                  FadeIn(lo), None, FadeIn(kc), LaggedStart(*[FadeIn(b, shift=UP*.2) for b in kb[:1]]), LaggedStart(*[FadeIn(b, shift=UP*.2) for b in kb[1:]], lag_ratio=.3))
        self.wipe()
        au = shot("p09_audit.png", w=12.6).move_to(UP*.6); fa = frame(au)
        a2 = T(r"The page ranks its own weaknesses: loss gap, sign errors, detectors, seams, overhead", 26, MUTED, w=12).move_to(DOWN*2.6)
        self.beat("The same page also contains a critical audit, and I want you to look at it, because it is the antidote to the animation. | "
                  "It ranks the open problems: | first, a six and a half times gap between the best per photon loss and the one percent target; | second, linear optical GHZ assembly that makes sign errors "
                  "twenty five times above threshold; | then the need for true photon number resolving detectors, the cost of distillation at the seams, and the overhead of physical over logical qubits.",
                  [FadeIn(au), Create(fa)], FadeIn(a2), Create(hl(au, .0, .0, .33, .5, CORAL)), Create(hl(au, .33, .0, .66, .5, CORAL)), Create(hl(au, .66, .0, 1.0, .5, GOLD)))

        # ---------------- 6
        self.sec("More than one chip, and the hardware files")
        more = VGroup(
            note(r"64Q mode", r"four 4x4 chiplets, 64 sites, joined by an optical seam or a torus", BLUE_, w=3.6),
            note("Live QEC", r"Steane [[7,1,3]] on 13 lanes, and surface $d=5$ recovery", TEAL, w=3.6),
            note("Bitstream and GDSII", r"inspect the 7-stage bitstream; build or reprogram binary GDSII; export project JSON", GOLD, w=3.6)).arrange(RIGHT, buff=.35, aligned_edge=UP).move_to(UP*.6)
        self.beat("The studio does more than one chip. | A switch at the top changes to the sixty four qubit mode: four chiplets of sixteen sites, joined through an optical seam. "
                  "The same program is routed across them, and seam links are drawn in a different colour. | There is a live error correction panel, which injects a fault into a Steane code on thirteen lanes, "
                  "or a distance five surface code, and shows the decoder recovering. | And at the end of the page you can inspect the seven stage bitstream, build a real binary GDSII layout of the chip, "
                  "reprogram it, and export the whole project as JSON.",
                  None, FadeIn(more[0]), FadeIn(more[1]), FadeIn(more[2]))
        tst = T(r"server and page are themselves tested: \texttt{test/t\_pramatra\_web.jl}", 28, MUTED).move_to(DOWN*2.2)
        self.beat("One last detail, which matters for trust. The studio server is part of the test suite. | A test file starts it, calls every route, and checks the answers against the same results "
                  "the paper quotes, so the page cannot quietly drift away from the science.", None, FadeIn(tst))

        self.closing("Let me sum up the tour.| The studio is one page, backed by the real Julia models, that takes OpenQASM all the way to clocked events on the four by four die.| "
                     "Every compile stage is visible, from parsing to the binary event file, and the replay check proves the events reproduce the result.| "
                     "The animator and the control bus let you watch, and debug, a one way computation cycle by cycle.| "
                     "And the same page carries its own critical audit. Everything you see in it is simulation; nothing here has touched a real chip.",
                     r"One page: OpenQASM in, clocked chip events out, backed by the Julia models",
                     r"Seven visible compile stages; the \texttt{.qpue} replay is exact",
                     r"Animator and control bus: watch and debug cycle by cycle",
                     r"The built-in audit keeps it honest: all of it is simulation")
