from common import *

def trace(maxc=200):
    """events of the compiled Shor-15 trace (R/pramatra/shor15_boosted_trace.tsv)"""
    ev = []
    for l in open(os.path.join(DATA, "p01_trace.tsv")):
        if l.startswith("#") or l.startswith("cycle"): continue
        f = l.rstrip("\n").split("\t")
        if int(f[0]) <= maxc: ev.append((int(f[0]), f[2], int(f[3])))
    return ev

ECOL = dict(NODE=BLUE_, BOND=TEAL, LINK=GOLD, HERALD=LIME, PHASE=VIO, READ=CORAL, CLICK=CORAL, READZ="#F29BC3", CLICKZ="#F29BC3", BIT=INK, SPARE=MUTED)

def sitegrid(s=1.05):
    g = chip(4, 4, s=s)
    lab = VGroup(*[T("s%d" % (4*r+c), 18, MUTED).next_to(g.N[(r, c)], UR, .02) for r in range(4) for c in range(4)])
    return g, lab

class S01(Talk):
    num, title, sub = 1, "What PRAMATRA is", "a map of the whole film"
    def construct(self):
        self.opening("Welcome. This film explains PRAMATRA, a design for a photonic quantum processor, from the physics of a single photon all the way to the parts list on an optical table. Before we start, one rule for the whole film: everything you will see is simulation. Nothing has been fabricated, and no photon has been detected yet.")

        # ---------------------------------------------------------------- 0
        self.sec("Why build a quantum processor out of light?")
        pro = col(T(r"\textbf{for}", 32, TEAL), T("photons barely interact with their surroundings", 28, w=5.6),
                  T("they fly at the speed of light down a waveguide", 28, w=5.6), T(r"the \texttt{sin810} design runs at room temperature", 28, w=5.6), buff=.35).move_to(LEFT*3.3+UP*.3)
        con = col(T(r"\textbf{against}", 32, CORAL), T("photons barely interact with each other", 28, w=5.6),
                  T("two-photon gates are probabilistic, announced by detectors", 28, w=5.6), T("every lost photon is lost information", 28, w=5.6), buff=.35).move_to(RIGHT*3.3+UP*.3)
        self.beat("Why light at all? | Photons barely notice their surroundings, so a photonic qubit keeps its state for as long as it flies. They travel down waveguides at the speed of light, and one variant of this design runs entirely at room temperature. | But the same property cuts the other way. Photons barely notice each other either, so a gate between two of them must be built from interference and measurement. Such gates are probabilistic, and every photon lost on the way is information lost.",
                  None, RT(3, LaggedStart(*[FadeIn(x) for x in pro], lag_ratio=.4)), RT(3, LaggedStart(*[FadeIn(x) for x in con], lag_ratio=.4)))
        ls = card("the central number of the whole design", r"loss per link photon: best design 6.55\%, target $\le 1.0\%$ (website audit)", w=11, color=GOLD).move_to(DOWN*2.9)
        self.beat("That is why one number will follow us through the whole film: the fraction of photons lost per link. | The best design so far loses six point five five percent per link photon, and the audit's target is one percent or less. Keep that gap of six and a half times in mind.",
                  [pro.animate.shift(UP*.3), con.animate.shift(UP*.3)], ls)

        # ---------------------------------------------------------------- 1
        self.sec("One sentence")
        s1 = T(r"\textbf{one-way, measurement-based photonic QPU}", 40, GOLD).move_to(UP*2.3)
        g, lab = sitegrid(); grid = VGroup(g, lab).move_to(DOWN*.55+LEFT*2.6)
        n16 = card("16 qubit sites", r"$s_0 \dots s_{15}$ on a $4\times4$ grid; each holds one live photonic lane in a delay loop", w=4.6, color=BLUE_).move_to(RIGHT*3.9+UP*.5)
        n24 = card("24 link tiles", "nearest-neighbour, or all-to-all through a PG-OCS", w=4.6, color=TEAL).move_to(RIGHT*3.9+DOWN*1.75)
        self.beat("In one sentence, PRAMATRA is a one way, measurement based, photonic quantum processor. | Its core is a four by four grid of sixteen qubit sites, named s zero to s fifteen. | Each site holds a single live photonic lane, circulating in a delay loop of optical fibre.",
                  Write(s1), [Create(g.nodes), FadeIn(lab)], n16)
        self.beat("Neighbouring sites are joined by link tiles. A four by four grid has twenty four nearest neighbour edges, | so the chip carries twenty four link tiles. | A later part shows how an optical circuit switch can instead connect every site to every other one.",
                  RT(2, Create(g.edges)), n24, [l.animate.set_stroke(GOLD, 5) for l in list(g.edges)[::5]])
        inner = [(1, 1), (1, 2), (2, 1), (2, 2)]
        cr = T(r"crossing sites $s_5, s_6, s_9, s_{10}$: multimode crossings, 1.6 mdB each", 28, CORAL).move_to(DOWN*3.4)
        self.beat("Four of the sites sit in the middle of the grid: s five, s six, s nine and s ten. | Their photons must cross other guides on the way to the detectors at the edge of the chip, | so the design uses multimode crossings, rated at one point six milli decibels each.",
                  g.paint([inner], [CORAL]), cr, [Indicate(g.N[v], color=CORAL) for v in inner])

        # ---------------------------------------------------------------- 2
        self.sec("Measurement-based computing in one picture")
        P = {i: np.array([-5.2+1.3*i, .9+.5*math.sin(i), 0]) for i in range(8)}
        net = Net(P, [(i, i+1) for i in range(7)], names={i: "" for i in P}, r=.22, edge=TEAL, ew=4, label=False)
        a = T("first build an entangled chain of photons", 30).move_to(UP*2.5)
        b = T(r"then measure them one by one; each measurement angle is a program step", 30).move_to(DOWN*1.3)
        self.beat("The phrase one way needs a picture. | We first build a chain of photons that are all entangled with their neighbours. | Then we measure them, one after another. The angle we choose for each measurement is the program. The entanglement is used up as we go, which is why it is called one way.",
                  a, RT(2.5, Create(net)), [b] + [net.N[i][0].animate.set_fill(GOLD, 1) for i in range(4)])
        self.beat("The answer of one measurement steers the next one. | This feed forward is the heart of the control system, | and it must happen before the next photon leaves its delay loop.",
                  [net.N[i][0].animate.set_fill(MUTED, 1) for i in range(4)], [net.hot([(3, 4)], CORAL, 6)], [net.N[4][0].animate.set_fill(CORAL, 1)])

        # ---------------------------------------------------------------- 3
        self.sec("Two native operations")
        cz = card("CZ link tile (heralded)", r"succeeds 50\% of the time, or 75\% with Grice boosting; a herald says when", w=5.6, color=GOLD).move_to(LEFT*3.4+UP*1.2)
        hz = card(r"one-qubit step $H\cdot Z(\alpha)$", "teleports the state onto a fresh node; any one-qubit unitary needs at most 2 steps", w=5.6, color=BLUE_).move_to(RIGHT*3.4+UP*1.2)
        self.beat("The machine has only two native operations. | The first is the controlled Z link tile. It is heralded: it works half of the time, or three quarters of the time with Grice boosting, and a detector click tells us whether it worked. | The second is the one qubit step, a Hadamard times a Z rotation by alpha, which teleports the state onto a fresh photon. Any single qubit gate needs at most two such steps.",
                  None, cz, hz)
        pf = M(r"x \leftarrow s \oplus \mathrm{parity},\qquad \phi \leftarrow \pi x + p_b", size=46).move_to(DOWN*1.6)
        pfl = T("Pauli frame: corrections are bookkept, not applied", 28, MUTED).next_to(pf, DOWN, .35)
        self.beat("Because measurement outcomes are random, every step leaves a Pauli correction behind. | Instead of fixing it at once, the controller keeps a Pauli frame: a bit x updated from the outcome and a parity, | and a phase phi equal to pi times x plus an offset. The corrections are folded into the next measurement angle.",
                  None, Write(pf), pfl)

        # ---------------------------------------------------------------- 4
        self.sec("A program is a list of events")
        ev = trace(); ln = 5; W, H = 11.5, 3.2; x0, y0 = -5.75, -2.2
        ax = VGroup(*[Line([x0, y0+H*(k+.5)/ln, 0], [x0+W, y0+H*(k+.5)/ln, 0], color=PANEL, stroke_width=10) for k in range(ln)])
        lt = VGroup(*[T("lane %d" % k, 20, MUTED).next_to([x0, y0+H*(k+.5)/ln, 0], LEFT, .1) for k in range(ln)])
        cmax = max(c for c, _, _ in ev)
        ticks = VGroup(*[Line([x0+W*c/cmax, y0+H*(l+.2)/ln, 0], [x0+W*c/cmax, y0+H*(l+.8)/ln, 0], color=ECOL[e], stroke_width=2.5) for c, e, l in ev if e != "SPARE"])
        hd = T(r"compiled Shor-15 trace: %d events, %d clock cycles of 1 ns" % (len(ev), cmax), 28).move_to(UP*2.4)
        vocab = VGroup(*[T(e, 22, ECOL[e]) for e in ["NODE", "BOND", "LINK", "HERALD", "PHASE", "READ", "CLICK", "READZ", "CLICKZ", "BIT"]]).arrange(RIGHT, buff=.3).move_to(UP*1.65)
        self.beat("What does a PRAMATRA program look like when it reaches the hardware? | It is a list of timed events, from a vocabulary of ten words: node, bond, link, herald, phase, read, click, and so on. | Here is the real event trace of the compiled Shor fifteen circuit, drawn lane by lane. Each tick is one event; the colours are the event kinds.",
                  hd, vocab, RT(3.5, FadeIn(ax), FadeIn(lt), LaggedStart(*[Create(t) for t in ticks], lag_ratio=.002)))
        cur = Line([x0, y0-.1, 0], [x0, y0+H+.1, 0], color=GOLD, stroke_width=3)
        self.beat("The controller reads this list like a player piano reads a roll. | At each nanosecond it creates photons, fuses them, sets phases and reads detectors, | and the whole factoring demonstration fits in fewer than two hundred cycles.",
                  Create(cur), RT(5, cur.animate.shift(RIGHT*W)), None)

        self.wipe()
        rec = VGroup(*[VGroup(Rectangle(width=w*.28, height=.8, stroke_color=c, stroke_width=2, fill_color=PANEL, fill_opacity=1), T(n, 17, c))
                       for n, w, c in [("cycle", 8, GOLD), ("phase", 8, VIO), ("node", 4, BLUE_), ("node2", 4, BLUE_), ("step", 4, TEAL), ("lane", 2, LIME), ("lane2", 2, LIME), ("tile", 2, CORAL), ("try", 2, CORAL), ("dac", 2, INK)]])
        for r in rec: r[1].move_to(r[0])
        rec.arrange(RIGHT, buff=0).move_to(UP*.6)
        rl = T(r"one \texttt{.qpue} record: 40 bytes", 30).next_to(rec, UP, .45)
        rh = T(r"header: magic \texttt{QPUEVT01}, record size, lanes, events, clock MHz", 26, MUTED).next_to(rec, DOWN, .45)
        rs = T(r"blind Shor, $N=15$: 63\,194 events, 2\,527\,880 bytes", 28, GOLD).next_to(rh, DOWN, .5)
        self.beat("On disk, this list is a binary file with the extension q p u e. | After a short header, each event is a fixed record of forty bytes: the cycle, the phase, the nodes, the lane, the tile, the attempt number and the sixteen bit DAC word. | The blind Shor fifteen circuit, which we meet in part ten, becomes sixty three thousand such events, two and a half megabytes.",
                  rl, RT(2, LaggedStart(*[FadeIn(r) for r in rec], lag_ratio=.15), FadeIn(rh)), rs)

        # ---------------------------------------------------------------- 5
        self.sec("Two substrates, two dies")
        A = card("A: all-photonic", r"guarded-leaf MBQC with Grice 75\% fusion", w=5.2, color=GOLD).move_to(LEFT*3.3+UP*1.3)
        B = card("B: spin-photon", r"TLS $^{167}$Er$^{3+}$:LiNbO$_3$ cavities", w=5.2, color=VIO).move_to(RIGHT*3.3+UP*1.3)
        d1 = card("sin810", r"passive Si$_3$N$_4$ + TiN heaters, 810 nm, room temperature", w=5.2, color=TEAL).move_to(LEFT*3.3+DOWN*1.6)
        d2 = card("soi1310", "SOI/SiN hybrid with electro-optic phase, 1310 nm", w=5.2, color=BLUE_).move_to(RIGHT*3.3+DOWN*1.6)
        self.beat("Entanglement can come from two different substrates. | Substrate A is all photonic: small guarded leaves of entangled photons, joined by Grice boosted fusion. | Substrate B uses erbium ions in lithium niobate cavities, which emit photons entangled with their spin.",
                  None, A, B)
        self.beat("The chip itself comes in two variants. | The sin810 die is passive silicon nitride with titanium nitride heaters, working at eight hundred and ten nanometres at room temperature. | The soi1310 die is a silicon on insulator hybrid with fast electro optic phase shifters at thirteen ten nanometres.",
                  None, d1, d2)

        # ---------------------------------------------------------------- 6
        self.sec("What is simulated, what is not built")
        sim = ["FDTD fields and tile S-matrices", "Monte-Carlo error correction", r"GDSII layout (DRC against an \emph{assumed} 27-rule deck)", r"the \texttt{.qpue} event replay", "OCS and LLM traffic"]
        nb = ["the chip", "the photon sources", "the detectors", "the FPGA firmware", "the decoder ASIC"]
        h1 = T(r"\textbf{simulated}", 34, TEAL).move_to(LEFT*3.4+UP*2.4); h2 = T(r"\textbf{not built}", 34, CORAL).move_to(RIGHT*3.4+UP*2.4)
        c1 = col(*[T(s, 26, w=5.8) for s in sim], buff=.28).next_to(h1, DOWN, .4); c2 = col(*[T(s, 26, w=5) for s in nb], buff=.28).next_to(h2, DOWN, .4)
        c1.align_to(h1, LEFT).shift(LEFT*1); c2.align_to(h2, LEFT)
        self.beat("Let us be blunt about the status. | On the left is what exists, as simulation: electromagnetic fields from FDTD, Monte Carlo error correction, a GDSII layout checked against an assumed design rule deck, an event replay, and switch traffic. | On the right is what has not been built: the chip, the sources, the detectors, the firmware and the decoder. The parts list at the end of the film is a priced plan, nothing more.",
                  [FadeIn(h1), FadeIn(h2)], RT(3, LaggedStart(*[FadeIn(x) for x in c1], lag_ratio=.3)), RT(3, LaggedStart(*[FadeIn(x) for x in c2], lag_ratio=.3)))
        aud = card("the design audited itself", "the v1 to v2 review found 5 electromagnetic or calibration defects and 4 architectural bottlenecks", w=11, color=GOLD).move_to(DOWN*3.0)
        self.beat("The project also audited itself. | Going from version one to version two, the review found five electromagnetic or calibration defects and four architectural bottlenecks, and you will meet each of them in the film.",
                  [c1.animate.shift(UP*.35), c2.animate.shift(UP*.35), h1.animate.shift(UP*.35), h2.animate.shift(UP*.35)], aud)

        # ---------------------------------------------------------------- 6b
        self.sec("A first look at the results")
        r1 = card("FDTD", r"compact 4th-order solver: measured order $p = 4.000$ (Yee: 1.998); error 91 to 824 times smaller", w=5.6, color=TEAL, bs=26)
        r2 = card("compiler", r"Shor-15: two-qubit gates 44 $\to$ 5, clock cycles 925 $\to$ 133", w=5.6, color=BLUE_, bs=26)
        r3 = card("Shor, blind circuits", r"15, 21, 33 and 35 factored in simulation, with 16 to 32 shots", w=5.6, color=GOLD, bs=26)
        r4 = card("scale-out", r"PG(3,16): 4369 chiplets, 69\,904 sites, 2904 logical qubits at $d=12$ (on paper)", w=5.6, color=VIO, bs=26)
        rr = VGroup(r1, r2, r3, r4).arrange_in_grid(2, 2, buff=(.4, .4)).move_to(DOWN*.2)
        self.beat("Here is a first taste of what the simulations show, each item explained later in its own part. | The compact fourth order field solver really converges at fourth order, against second order for the classic Yee scheme, with errors up to eight hundred times smaller. | The transpiler cuts the Shor fifteen circuit from forty four two qubit gates to five. | Circuits that do not assume the answer factor fifteen, twenty one, thirty three and thirty five, in simulation and with only sixteen to thirty two shots. | And on paper, a projective geometry of four thousand three hundred chiplets would hold almost three thousand logical qubits.",
                  None, r1, r2, r3, r4)
        self.beat("Each of these numbers comes with caveats, and the film states them where they belong. | For example, the simpler Shor demonstrators compile in the known answer, and the error correction tables assume loss figures that no chip has yet reached.",
                  None, [Indicate(r3, color=CORAL), Indicate(r4, color=CORAL)])

        # ---------------------------------------------------------------- 7
        self.sec("The map of the film")
        parts = ["What PRAMATRA is", "Light as qubits", "Entanglement", "The PIC ASIC", "FDTD of the PIC", "Design and optimisation", "Compiler and transpiler", "Control and the clock",
                 "The QASM IDE", "Shor's algorithm", "Debug and verification", "Error correction", "Optical circuit switches", "Scale-out", "Limits, open problems", "Assembling the QPU"]
        cols = [GOLD]*4 + [TEAL]*2 + [BLUE_]*3 + [VIO]*1 + [LIME]*1 + [CORAL]*3 + [MUTED] + [GOLD]
        tiles = VGroup()
        for i, (p, c) in enumerate(zip(parts, cols)):
            r = RoundedRectangle(corner_radius=.1, width=3.05, height=1.25, stroke_color=c, stroke_width=2.5, fill_color=PANEL, fill_opacity=1)
            t = VGroup(T(r"\textbf{%d}" % (i+1), 26, c), T(p, 22, w=2.7)).arrange(DOWN, buff=.1).move_to(r)
            tiles.add(VGroup(r, t))
        tiles.arrange_in_grid(4, 4, buff=(.25, .22)).move_to(DOWN*.35)
        self.beat("Here is the map of the film, in sixteen parts. | Parts one to four set up the physics: light as qubits, entanglement, and the photonic chip that holds them. | Part five is the heart of the analysis: finite difference time domain simulation of every tile on the chip. Part six turns those fields into a design, with trimming and a loss budget.",
                  None, RT(2, LaggedStart(*[FadeIn(t) for t in tiles[:4]], lag_ratio=.2)), RT(2, LaggedStart(*[FadeIn(t) for t in tiles[4:6]], lag_ratio=.3)))
        self.beat("Parts seven to nine are the software: the compiler and transpiler, the control system with its one gigahertz clock, and the browser based QASM studio. | Part ten runs Shor's algorithm, and part eleven shows how all of it was tested and debugged. | Parts twelve to fourteen tackle error correction, optical circuit switches and scale out, from one four by four chip to thousands of sites. | Then come the honest limits, and finally we assemble the machine, component by component.",
                  RT(2, LaggedStart(*[FadeIn(t) for t in tiles[6:9]], lag_ratio=.3)), RT(1.5, LaggedStart(*[FadeIn(t) for t in tiles[9:11]], lag_ratio=.3)), RT(2, LaggedStart(*[FadeIn(t) for t in tiles[11:14]], lag_ratio=.3)), RT(1.5, LaggedStart(*[FadeIn(t) for t in tiles[14:]], lag_ratio=.3)))
        self.beat("Two parts deserve special attention. | The FDTD analysis of the chip, | and the scale out from one chip to many. Those are where the design either stands or falls.",
                  None, Indicate(tiles[4], color=GOLD, scale_factor=1.15), Indicate(tiles[13], color=GOLD, scale_factor=1.15))

        # ---------------------------------------------------------------- 8
        self.sec("Where the numbers come from")
        src = col(T(r"FDTD, Monte-Carlo and compiler runs: \texttt{julia/MetaFD/results/}", 28),
                  T(r"monograph: 16 chapters and 2 appendices", 28),
                  T(r"live studio: \texttt{http://localhost:8795/}", 28), buff=.5).move_to(UP*.6)
        warn = card("reading rule", r"``verified'' in this film always means \emph{verified in simulation}", w=10, color=CORAL).move_to(DOWN*2.3)
        self.beat("Every number in this film comes from a file in the project. | The simulation results are in the MetaFD results folder; | the design is written up in a monograph of sixteen chapters and two appendices; | and the live studio, which we will tour in part nine, runs in a web browser.",
                  None, src[0], src[1], src[2])
        self.beat("So whenever you hear the word verified, | please read it as verified in simulation. That is the honest strength of this work, and also its limit.",
                  None, warn)

        self.closing("Let us collect the main ideas of this first part. | PRAMATRA is a one way photonic processor: sixteen sites on a four by four grid, joined by twenty four link tiles. | It has two native operations, a heralded controlled Z and a teleporting one qubit step, with a Pauli frame for corrections. | A program reaches the hardware as a timed list of events. | And everything you will see is simulation; nothing has been built yet.",
                     r"PRAMATRA: one-way photonic QPU, 16 sites on a $4\times4$ grid, 24 link tiles",
                     r"native ops: heralded CZ (50\% or 75\%) and the teleporting $H\cdot Z(\alpha)$ step",
                     r"programs become timed event lists (\texttt{.qpue})",
                     "all results are simulation; nothing is fabricated")
