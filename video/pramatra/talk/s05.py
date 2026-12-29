from common import *
L10 = math.log10

def plotbox(xr, yr, w=6.2, h=4.2, xl="", yl=""):
    ax = Axes(x_range=xr, y_range=yr, x_length=w, y_length=h, tips=False,
              axis_config=dict(color=MUTED, stroke_width=2, include_ticks=True), x_axis_config=dict(include_ticks=False))
    ax.x_axis.shift(ax.c2p(xr[0], yr[0])-ax.x_axis.get_start())
    g = VGroup(ax)
    if xl: g.add(T(xl, 24, MUTED).next_to(ax, DOWN, .45))
    if yl: g.add(T(yl, 24, MUTED).rotate(PI/2).next_to(ax, LEFT, .55))
    return ax, g

def curve(ax, xs, ys, c, r=.07):
    pts = [ax.c2p(x, y) for x, y in zip(xs, ys)]
    return VGroup(VMobject(stroke_color=c, stroke_width=4).set_points_as_corners(pts), *[Dot(p, r, color=c) for p in pts])

class S05(Talk):
    num, title, sub = 5, "FDTD of the PIC", "solving Maxwell's equations on every tile of the chip"

    def construct(self):
        self.opening("Part five is the heart of the film. Before anyone draws a mask, we have to know what light actually does inside every tile of the chip. "
                     "We find out by solving Maxwell's equations on a grid, step by step in time. That is the finite-difference time-domain method, F D T D. "
                     "Remember, all of this is simulation. No chip has been fabricated, and no photon has been detected.")

        # ---------------------------------------------------------------- 1
        self.sec("Why a full-wave solver")
        wg = waveguides(2, L=11, sep=.9, color=BLUE_, w=8).shift(UP*.9)
        bend = VGroup(*[ArcBetweenPoints(LEFT*1.2+UP*(.45*s), RIGHT*1.2+UP*(.45*s+.0), angle=-.6*s, color=BLUE_, stroke_width=8) for s in (1, -1)]).shift(UP*.9)
        ph = Dot(wg[0].get_start(), .13, color=GOLD)
        c1 = card("Circuit models assume", r"a coupler is a number $\kappa$, a guide is a phase $\beta L$, nothing reflects", 5.8, MUTED, 28, 26).move_to(LEFT*3.4+DOWN*2)
        c2 = card("FDTD computes", r"the field itself: modes, reflections, radiation, crosstalk, from $\nabla\times E$ and $\nabla\times H$", 5.8, GOLD, 28, 26).move_to(RIGHT*3.4+DOWN*2)
        self.beat("A photonic chip is a network of glass and silicon wires, a few hundred nanometres wide. | A photon travels down one of them, | and wherever two guides come close, part of its wave leaks across. | "
                  "A circuit model replaces each coupler by a single number and each guide by a phase. That is fast, and it is what the compiler uses. | "
                  "But the circuit model cannot tell you that the number is right. Only a full-wave solver sees the actual field, including the reflections and the light that radiates away.",
                  Create(wg), FadeIn(ph), ph.animate(run_time=2).move_to(wg[0].get_end()), c1, c2)
        self.beat("So the workflow in PRAMATRA is: | draw the tile, | run FDTD on it, | extract the scattering matrix, the S matrix, | and hand that matrix to the quantum simulator, so that every gate the compiler emits is backed by a field computation.",
                  None, *[x for x in self._flow()])

        # ---------------------------------------------------------------- 2
        self.sec("Yee versus the compact fourth-order scheme")
        yee = self._grid(LEFT*3.6+UP*.6, "Yee (1966)", BLUE_)
        cmp_ = self._grid(RIGHT*3.6+UP*.6, "compact 4th order", GOLD, compact=True)
        self.beat("The classic grid is Kane Yee's. Electric and magnetic field components sit on staggered points, half a cell apart, | and each derivative is a simple difference of two neighbours. | "
                  "That is second-order accurate: halve the cell and the error drops by four.",
                  yee, None, M(r"f'_i \approx \frac{f_{i+1/2}-f_{i-1/2}}{h}", r"+\,O(h^2)", size=34).move_to(LEFT*3.6+DOWN*2.4))
        eq = M(r"\alpha f'_{i-1}+f'_i+\alpha f'_{i+1}=a\,\frac{f_{i+1/2}-f_{i-1/2}}{h}", size=34).move_to(RIGHT*3.4+DOWN*2.1)
        co = M(r"\alpha=\tfrac{1}{22},\quad a=\tfrac{12}{11},\quad O(h^4)", size=30, color=GOLD).next_to(eq, DOWN, .3)
        self.beat("MetaFD, the solver behind PRAMATRA, keeps the same staggered grid but couples neighbouring derivatives together. | "
                  "Each derivative now depends on its two neighbours through a small tridiagonal system, | with alpha equal to one twenty-second and a equal to twelve elevenths. | "
                  "Solving a tridiagonal system is cheap, one sweep forward and one back, and the reward is fourth-order accuracy: halve the cell and the error drops by sixteen.",
                  cmp_, eq, co, None)
        self.beat("Time stepping uses a Yoshida composition, sixth order in these tests, | so the error that remains is dominated by space, which is exactly what we want to measure next.",
                  None, None)

        # ---------------------------------------------------------------- 3
        self.sec("Convergence: does the order really hold?")
        N = [16, 24, 32, 48]; c4 = [4.411e-4, 8.712e-5, 2.756e-5, 5.445e-6]; y2 = [4.029e-2, 1.793e-2, 1.009e-2, 4.485e-3]
        ax, axg = plotbox([1.15, 1.75, .1], [-5.6, -1, 1], w=6.4, h=4.6, xl=r"cells per wavelength $N$ (log)", yl=r"error (log)")
        axg.move_to(LEFT*2.7+DOWN*.25)
        xt = VGroup(*[T(str(n), 22, MUTED).next_to(ax.c2p(L10(n), -5.6), DOWN, .12) for n in N])
        yt = VGroup(*[M(r"10^{%d}" % k, size=24, color=MUTED).next_to(ax.c2p(1.15, k), LEFT, .12) for k in (-5, -4, -3, -2)])
        cy = curve(ax, [L10(n) for n in N], [L10(v) for v in y2], BLUE_); cc = curve(ax, [L10(n) for n in N], [L10(v) for v in c4], GOLD)
        ly = T(r"Yee: $p=1.998$", 26, BLUE_).next_to(ax.c2p(1.75, L10(4.485e-3)), UR, .05).shift(LEFT*1.4+UP*.25)
        lc = T(r"compact-4: $p=4.000$", 26, GOLD).move_to(ax.c2p(1.33, -5.0))
        self.beat("The first test is the cleanest one possible: a smooth plane wave on a two-dimensional periodic grid, where the exact answer is known. | "
                  "We plot the error against the number of cells per wavelength, on logarithmic axes, so that a scheme of order p is a straight line of slope minus p. | "
                  "Yee's points fall on a line of slope one point nine nine eight. | The compact scheme falls on a line of slope four point zero zero zero, exactly as theory says.",
                  None, RT(1.5, Create(axg), FadeIn(xt), FadeIn(yt)), RT(1.8, Create(cy), FadeIn(ly)), RT(1.8, Create(cc), FadeIn(lc)))
        tab = VGroup(*[T(r"$N=%d$: \ %s smaller" % (n, r), 26, w=4.6) for n, r in zip(N, (r"$91\times$", r"$206\times$", r"$366\times$", r"$824\times$"))]).arrange(DOWN, aligned_edge=LEFT, buff=.25)
        tb = box(col(T(r"\textbf{compact-4 error vs Yee}", 26, GOLD), tab, buff=.3), GOLD).move_to(RIGHT*4.3+UP*.2)
        self.beat("Read the gap. At sixteen cells per wavelength the compact error is ninety-one times smaller. | At forty-eight cells it is eight hundred and twenty-four times smaller: five times ten to the minus six, against four and a half times ten to the minus three. | "
                  "To match that with Yee you would need a grid roughly thirty times finer in each direction, and in two dimensions that is about a thousand times more cells.",
                  tb, None, None)
        self.wipe()
        self.beat("A plane wave is too kind, though. Real chips have sharp interfaces, where the material jumps from glass to silicon in one cell, and there the formal order is lost. "
                  "So the next tests are real structures with known answers.", T(r"\textbf{smooth fields are easy;\ \ sharp interfaces are the real test}", 34, CORAL))

        # ---------------------------------------------------------------- 4
        self.sec("Verification against independent answers")
        hs = [.024, .012, .006]; bc = [2.905, .323, .043]; by = [7.081, .675, .295]
        b1 = bars(by, [r"$h=%.3f$" % h for h in hs], w=4.4, h=2.6, color=BLUE_, fs=20, fmt="%.3f")
        b2 = bars(bc, [r"$h=%.3f$" % h for h in hs], w=4.4, h=2.6, color=GOLD, fs=20, fmt="%.3f", vmax=max(by))
        bb = VGroup(b1.move_to(LEFT*4.5+DOWN*.4), b2.move_to(RIGHT*.1+DOWN*.4))
        hd = VGroup(T(r"Yee $\Delta\lambda$ (nm)", 26, BLUE_).next_to(b1, UP, .5), T(r"compact-4 $\Delta\lambda$ (nm)", 26, GOLD).next_to(b2, UP, .5))
        st = card("Bragg cavity vs TMM", r"9 layers, $\Delta\varepsilon=6$. Sharp-interface order: compact $p=2.87$, Yee $p=2.21$", 3.1, TEAL, 26, 24).move_to(RIGHT*4.85+DOWN*.3)
        self.beat("Test two: a nine-layer Bragg microcavity with a large index contrast, compared against the transfer-matrix method, which is exact for layered media. | "
                  "We measure how far the computed resonance sits from the exact one. With Yee, the error falls from seven nanometres to three tenths of a nanometre. | "
                  "With the compact scheme it falls from two point nine to forty-three thousandths of a nanometre, seven times better at the finest grid. | "
                  "Because the interfaces are sharp, neither scheme keeps its formal order: the compact one reaches two point eight seven, Yee two point two one. Still clearly ahead.",
                  None, RT(1.5, FadeIn(b1), FadeIn(hd[0])), RT(1.5, FadeIn(b2), FadeIn(hd[1])), st)
        self.wipe()
        ring = VGroup(Circle(1.25, color=BLUE_, stroke_width=7), Line(LEFT*2.2+DOWN*1.55, RIGHT*2.2+DOWN*1.55, color=BLUE_, stroke_width=7),
                      Line(LEFT*2.2+UP*1.55, RIGHT*2.2+UP*1.55, color=BLUE_, stroke_width=7)).move_to(LEFT*4.2+DOWN*.2)
        glow = Circle(1.25, color=GOLD, stroke_width=14, stroke_opacity=.0).move_to(ring[0])
        r1 = card("Micro-ring, R = 1.9 $\\mu$m", r"FSR 25.6 nm (theory 25.9), Q 217 to 260. At $h=0.026\,\mu$m: drift $0.00$ nm (Yee $+5.32$ nm)", 6.6, BLUE_, 28, 26)
        r2 = card("Photonic-crystal nanobeam", r"10 holes; checked against an independent 2D sparse-LU FDFD solver: $\lambda=1.3747\,\mu$m", 6.6, VIO, 28, 26)
        r3 = card("3D trapezoidal guide (GF Fotonix)", r"$n_\mathrm{eff}$: FDE 2.5697, compact 2.5622, Yee 2.6112. $\|\nabla\cdot H\|$ at $6\times10^{-16}$", 6.6, TEAL, 28, 26)
        cards = col(r1, r2, r3, buff=.3).move_to(RIGHT*2.6+DOWN*.2)
        self.beat("Test three is a curved micro-ring resonator, radius one point nine micrometres. | Light circulates, and the ring rings at a ladder of wavelengths. | "
                  "The free spectral range comes out at twenty-five point six nanometres against twenty-five point nine from theory, with quality factor between two hundred and seventeen and two hundred and sixty. "
                  "On the finest grid the compact resonance has stopped moving: zero drift. Yee's is still five nanometres off.",
                  Create(ring), glow.animate.set_stroke(opacity=.8), r1)
        self.beat("Test four is a photonic-crystal nanobeam, ten holes in a strip, | checked against a completely different method, a frequency-domain solver with a sparse LU factorisation. | "
                  "And test five is fully three-dimensional: a trapezoidal waveguide from the GF Fotonix process. | The effective index from the compact scheme lands within seven thousandths of the mode solver, Yee is off by four hundredths, | and the divergence of the magnetic field stays at machine precision, so the scheme does not create fake magnetic charge.",
                  r2, None, r3, None, None)

        # ---------------------------------------------------------------- 5
        self.sec("Inside the link tile")
        maps = Group(*[fieldmap("field_link_%d.bin" % k, h=1.0).stretch_to_fit_width(11.6).stretch_to_fit_height(1.18) for k in (1, 2, 3, 4)]).arrange(DOWN, buff=.16).move_to(DOWN*.25+RIGHT*.5)
        labs = VGroup(*[T(r"guide %d" % k, 22, GOLD).next_to(m, LEFT, .2) for k, m in zip((1, 2, 3, 4), maps)])
        self.beat("Now the real thing. This is the computed magnetic field magnitude inside PRAMATRA's link tile, the passive four-mode circuit that fuses two photonic qubits. | "
                  "Light is launched into one input at the left and travels to the right. | Bright means strong field. Watch the energy split as it crosses the couplers, | and recombine into four output guides on the right.",
                  None, RT(2, FadeIn(maps[0]), FadeIn(labs[0])), None, None)
        self.beat("Here are the four launches, one per input port, each a separate FDTD run on a grid seventy-four by seven hundred and fifty-seven cells. | "
                  "Each run gives one column of the four by four scattering matrix. | Put the four columns together, and we have the tile, as the field sees it.",
                  RT(2.5, *[FadeIn(m) for m in maps[1:]], *[FadeIn(l) for l in labs[1:]]), None, None)
        self.wipe()
        tr = VGroup(*[T(r"$h=%s\,\mu$m: \ infidelity %s, trim %s rad" % (h, f, t), 28) for h, f, t in
                      (("0.032", r"$1.16\times10^{-6}$", "+0.9928"), ("0.020", r"$5.17\times10^{-7}$", "+0.9610"), ("0.016", r"$7.34\times10^{-7}$", "+1.1052"))]).arrange(DOWN, buff=.3, aligned_edge=LEFT)
        tb = box(col(T(r"\textbf{link tile at 1.310 $\mu$m, three grids}", 28, GOLD), tr, buff=.35), GOLD).move_to(UP*1.1)
        pz = card("Passive, zero-trim tile", r"path-matched lengths, no heater power: $F=0.999746$ at 1310 nm (untrimmed v1 was $0.30$). 810 nm SiN tile: $F=0.999690$", 11.5, TEAL, 28, 28).move_to(DOWN*2.0)
        self.beat("How good is that tile? We fit its lengths and solve for a single trim phase on three different grids. | "
                  "The link infidelity at thirteen ten nanometres sits around one part in a million on every grid, and the trim phase stays near one radian. That stability across grids is what tells you the answer is converged, not an artefact of the mesh. | "
                  "Then the design was made passive: lengths matched so that the heater runs at zero power. That passive tile reaches a fidelity of zero point nine nine nine seven four six. "
                  "The first untrimmed version scored zero point three, a reminder of why we simulate.",
                  None, tb, pz)

        # ---------------------------------------------------------------- 6
        self.sec("GHZ and CNOT tiles")
        g = fieldmap("field_ghz.bin", h=1.0).stretch_to_fit_width(12).stretch_to_fit_height(2.3).move_to(UP*1.55)
        c = fieldmap("field_cnot.bin", h=1.0).stretch_to_fit_width(12).stretch_to_fit_height(2.3).move_to(DOWN*1.55)
        gl = T(r"\textbf{GHZ tile}, 174 $\times$ 897 cells", 24, GOLD).next_to(g, DOWN, .1)
        cl = T(r"\textbf{CNOT circuit}, 149 $\times$ 1143 cells", 24, GOLD).next_to(c, DOWN, .1)
        self.beat("The same machinery runs on the larger tiles. At the top is the GHZ tile, which turns single photons into the three-photon entangled states that seed each site. | "
                  "You can see the field divide and travel through a tree of couplers. | "
                  "Below it is the full two-qubit CNOT circuit from the two-by-two prototype study, on a grid of one hundred forty-nine by eleven hundred and forty-three cells. | "
                  "Every bright stripe here is interference that a circuit model would only assume. The FDTD shows that it really happens where the layout says it should.",
                  RT(2, FadeIn(g), FadeIn(gl)), None, RT(2, FadeIn(c), FadeIn(cl)), None)
        self.wipe()
        rd = card("Read tile phase", r"linearised index model: worst error $+0.0101$ rad at $-3\pi/4$. Exact nonlinear model: $+0.00227$ rad", 11, CORAL, 30, 30).move_to(UP*1.2)
        kp = card("Coupler extracted from the GDSII", r"live FDTD on the generated mask: $\kappa=0.49957$ nominal, $0.49376$ at $3\sigma$", 11, TEAL, 30, 30).move_to(DOWN*1.4)
        self.beat("FDTD also catches bugs in our own models. The read tile, which sets a measurement angle, used a linearised model of the refractive index. | "
                  "That left a phase error of one hundredth of a radian at minus three pi over four. The exact nonlinear model brought it down to two thousandths. | "
                  "And the coupler that is actually drawn in the GDSII mask was cut out and simulated again: a splitting ratio of zero point four nine nine five seven, and still zero point four nine four at three sigma of process variation.",
                  None, rd, kp)

        # ---------------------------------------------------------------- 7
        self.sec("Tolerance corners and the pessimistic stress test")
        names = ["nominal", "realistic", r"3$\sigma$", "pess.\\ cross", "pess.\\ bar", "trim cross", "trim bar"]
        il = [.005, .026, .004, .035, .048, .042, .055]; xt = [61.5, 23.1, 30.0, 21.5, 20.4, 20.7, 19.7]
        bI = bars(il, names, w=6, h=2.3, color=CORAL, fs=17, fmt="%.3f").move_to(LEFT*3.4+DOWN*.6)
        bX = bars(xt, names, w=6, h=2.3, color=TEAL, fs=17, fmt="%.1f").move_to(RIGHT*3.5+DOWN*.6)
        hI = T(r"insertion loss (dB)", 26, CORAL).next_to(bI, UP, .45); hX = T(r"crosstalk suppression $-$XT (dB)", 26, TEAL).next_to(bX, UP, .45)
        top = T(r"2$\times$2 TFLN MZI switch, 7 corners in one batched run: grid 153$\times$1305, 542.8 s", 28, MUTED).move_to(UP*2.9)
        self.beat("A design that only works at its nominal dimensions is not a design. So the switch and coupler were pushed through seven process corners, all batched into one FDTD run on a grid of one fifty-three by thirteen oh five, taking about nine minutes. | "
                  "Insertion loss stays tiny: five thousandths of a decibel at nominal, and fifty-five thousandths in the worst trimmed bar state. | "
                  "Crosstalk is where corners bite. At nominal the wrong port is sixty-one and a half decibels down. In the pessimistic stacked corner it is only twenty-one and a half down, and with trim in the bar state, nineteen point seven.",
                  top, RT(2, FadeIn(bI), FadeIn(hI)), RT(2, FadeIn(bX), FadeIn(hX)))
        self.wipe()
        cn = ["nominal", "realistic", r"3$\sigma$", "pessimistic"]; pe = [1.335e-6, 9.164e-5, 1.236e-4, 1.484e-4]
        bp = bars([v*1e5 for v in pe], cn, w=6.5, h=3, color=VIO, fs=22, fmt="%.2f").move_to(LEFT*2.6+DOWN*.5)
        hp = T(r"Grice gate error ($\times10^{-5}$)", 28, VIO).next_to(bp, UP, .45)
        nt = card("Pessimistic corner", r"width $-20$ nm, line-edge roughness 4 nm: $p=1.484\times10^{-4}$", 4.2, CORAL, 28, 26).move_to(RIGHT*4.6+UP*.4)
        sens = card("OCS bend", r"$R_\mathrm{min}=6.7\,\mu$m: $T=0.781$; $27\,\mu$m: $T=0.9988$. LER 4 nm: XT $-18.1$ dB", 4.2, TEAL, 28, 26).move_to(RIGHT*4.6+DOWN*1.9)
        self.beat("For the fusion gate itself, the fifty-fifty coupler corners were carried all the way through to the error of the eight-mode Grice gate. | "
                  "Nominal gives about one in a million. Realistic foundry variation, nine in a hundred thousand. Three sigma, one point two in ten thousand. | "
                  "And the pessimistic corner, twenty nanometres too narrow with four nanometres of edge roughness, gives one point five in ten thousand. | "
                  "The switch fabric has its own sensitivities: a bend radius of six point seven micrometres passes only seventy-eight percent, so the layout uses twenty-seven.",
                  None, RT(2, FadeIn(bp), FadeIn(hp)), nt, sens)

        # ---------------------------------------------------------------- 7b
        self.sec("Physics checks: reciprocity, passivity, precision")
        sm = M(r"S=S^{T}", r"\qquad \sigma_{\max}(S)\le 1", size=44).move_to(UP*2.1)
        rc = card("Tapered 4-port coupler, 3 grids", r"$\|S-S^T\|$ about $2$--$6\times10^{-3}$; $\sigma_{\max}=1.00006$ (compact) vs $1.00213$ (Yee) on the coarse grid", 5.8, BLUE_, 28, 26).move_to(LEFT*3.4+DOWN*.4)
        fp = card("Float32 against Float64", r"max $|S_{32}-S_{64}|=3.3\times10^{-6}$ at $h=0.032\,\mu$m: single precision is enough on the GPU", 5.8, TEAL, 28, 26).move_to(RIGHT*3.4+DOWN*.4)
        xs = card("3D 90-degree crossing", r"plain: $T=0.768$ (1.15 dB). MMI: $T=0.900$ (0.46 dB), side crosstalk $-15$ dB", 11.5, GOLD, 28, 26).move_to(DOWN*2.85)
        self.beat("Beyond accuracy, a field solver must respect physics. Light going from port A to port B must behave like light going from B to A: the S matrix must equal its transpose. | "
                  "And a passive circuit cannot create energy, so no singular value of S may exceed one. | "
                  "On a tapered four-port coupler both checks hold to a few parts in a thousand. On the coarsest grid the compact scheme overshoots passivity by six parts in a hundred thousand, Yee by two in a thousand. | "
                  "Running in single precision changes the S matrix by only three parts in a million, which is why the GPU runs can use Float32. | "
                  "And the full three-dimensional runs settle a layout question: a plain ninety-degree crossing passes seventy-seven percent of the light, a multimode crossing ninety percent. That is why the inner sites of the chip use multimode crossings.",
                  sm, None, rc, fp, xs)

        # ---------------------------------------------------------------- 8
        self.sec("Verification and validation: what it does and does not prove")
        v1 = card("Verified (in simulation)", r"order 4.000; Bragg, ring, nanobeam and 3D checks against independent answers; tiles converged on 3 grids; corners mapped to gate error", 5.9, LIME, 28, 26).move_to(LEFT*3.4+UP*.4)
        v2 = card("Not proven", r"no fabricated chip, no measurement. Statistical audit (2000 shots, TVD $\le 0.0238$) was noiseless, single wavelength, $V=1$", 5.9, CORAL, 28, 26).move_to(RIGHT*3.4+UP*.4)
        self.beat("Let us be careful about what all this establishes. | Verification means the equations are solved correctly: the order is four, the answers match independent methods, and the tiles converge. That part is strong. | "
                  "Validation would mean the equations describe a real wafer, and that needs a fabricated chip and a measurement. We have neither. "
                  "Even the statistical audit, two thousand shots per circuit with total variation distance below two and a half percent, was run noiseless, at one wavelength, with perfect photon indistinguishability.",
                  None, v1, v2)
        self.beat("So the honest summary is: the field solver is trustworthy, the tile designs are robust in simulation across realistic corners, and the next step is a chip on a wafer.", None)

        self.closing("To sum up part five. | The compact fourth-order scheme converges at order four and beats Yee by up to eight hundred times. | "
                     "Real field maps of the link, GHZ and CNOT tiles produce the S matrices the quantum simulator uses. | "
                     "Corners from nominal to pessimistic keep the gate error near one in ten thousand. | And all of it is simulation, verified but not yet validated by a chip.",
                     r"compact-4: $p=4.000$ vs Yee $1.998$; up to $824\times$ smaller error",
                     r"field maps $\to$ S-matrix $\to$ quantum simulator; passive link tile $F=0.999746$",
                     r"pessimistic corner: gate error $1.5\times10^{-4}$, XT $-21.5$ dB",
                     r"verified in simulation; not yet validated on silicon")

    # helpers -------------------------------------------------------------
    def _flow(self):
        st = ["layout", "FDTD", "S-matrix", "quantum sim"]; cs = [MUTED, GOLD, TEAL, VIO]
        bx = [box(T(s, 30), c) for s, c in zip(st, cs)]
        g = VGroup(*bx).arrange(RIGHT, buff=.9).move_to(UP*2.6)
        ar = [Arrow(bx[i].get_right(), bx[i+1].get_left(), color=MUTED, buff=.08) for i in range(3)]
        return [FadeIn(bx[0]), [GrowArrow(ar[0]), FadeIn(bx[1])], [GrowArrow(ar[1]), FadeIn(bx[2])], [GrowArrow(ar[2]), FadeIn(bx[3])]]

    def _grid(self, c, name, color, compact=False):
        g = VGroup()
        for i in range(6):
            for j in range(4):
                p = np.array(c)+np.array([(i-2.5)*.7, (j-1.5)*.7, 0])
                g.add(Dot(p, .06, color=BLUE_)); g.add(Square(.12, color=CORAL, fill_opacity=1, stroke_width=0).move_to(p+np.array([.35, .35, 0])))
        hl = VGroup(*[Line(np.array(c)+np.array([(i-2.5)*.7, -1.4, 0]), np.array(c)+np.array([(i-2.5)*.7, 1.4, 0]), color=PANEL, stroke_width=1) for i in range(6)])
        lab = T(r"\textbf{%s}" % name, 28, color).next_to(g, UP, .3)
        out = VGroup(hl, g, lab)
        if compact:
            row_ = [np.array(c)+np.array([(i-2.5)*.7, -1.05, 0]) for i in (1, 2, 3)]
            out.add(VGroup(*[Circle(.18, color=GOLD, stroke_width=3).move_to(p) for p in row_]), Line(row_[0], row_[2], color=GOLD, stroke_width=3))
        else:
            p = np.array(c)+np.array([-.5*.7+.35, -1.05+.35, 0])
            out.add(Circle(.18, color=BLUE_, stroke_width=3).move_to(np.array(c)+np.array([-.5*.7, -1.05, 0])))
        return out
