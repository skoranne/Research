from common import *

def stack(parts, x, w=1.3, scale=.075, cols=PAL):
    """vertical stacked bar: parts = [(name, pct)], scale frame-units per percent"""
    g = VGroup(); y = -2.6
    for i, (n, v) in enumerate(parts):
        r = Rectangle(width=w, height=max(v*scale, .01), fill_color=cols[i % len(cols)], fill_opacity=1, stroke_color=BG, stroke_width=1).move_to([x, y, 0], DOWN)
        g.add(r); y += v*scale
    return g

class S06(Talk):
    num, title, sub = 6, "Design and optimisation", "trim, path matching, corners, yield and the loss budget"

    def construct(self):
        self.opening("Part six is about turning a tile that works in principle into a tile that works on a real wafer, and then counting every fraction of a percent of light that the machine loses. "
                     "As before, every number here is from simulation.")

        # 1 ---------------------------------------------------------------
        self.sec("The link tile has one knob")
        wg = waveguides(4, L=11, sep=.55, color=BLUE_, w=5).shift(UP*1.2)
        cp = VGroup(*[RoundedRectangle(corner_radius=.1, width=1.2, height=.75, stroke_color=GOLD, stroke_width=3).move_to([x, 1.2+dy, 0]) for x, dy in ((-3, .275), (-3, -.825), (0, -.275), (3, .275), (3, -.825))])
        ht = Rectangle(width=1.6, height=.22, fill_color=CORAL, fill_opacity=.9, stroke_width=0).move_to([1.6, 1.2-.275, 0])
        htl = T(r"trim phase $\theta$", 26, CORAL).next_to(ht, DOWN, .5)
        self.beat("Here is the link tile again, drawn as a circuit: four guides, | a few directional couplers, | and one phase section that we are allowed to tune, the trim phase theta.",
                  Create(wg), Create(cp), [FadeIn(ht), FadeIn(htl)])
        e = M(r"\theta^\star=\arg\min_\theta\ \sum_{k=1}^{8}\bigl(1-F_k(\theta)\bigr)", size=38).move_to(DOWN*1.4)
        nb = T(r"all 8 heralded outcomes, physical branch $\theta\in[0,\pi)$", 28, MUTED).next_to(e, DOWN, .35)
        self.beat("Calibration is an optimisation. The fused link can end in eight different heralded outcomes, and each outcome has its own fidelity. | "
                  "The canonical trim picks the single theta that is best across all eight of them, | restricted to the physical branch between zero and pi.",
                  None, e, nb)
        wr = card("Lesson from an earlier version", r"a trim tuned on only 4 of the 8 outcomes jumped to a branch $-\pi/2$ away", 10.5, CORAL, 28, 28).move_to(DOWN*3.0)
        self.beat("Why insist on eight? An earlier version tuned the trim on only four outcomes. The optimiser happily found a solution that was off by minus pi over two on the others, a branch jump. Every outcome must count.",
                  [FadeOut(nb), FadeIn(wr)])

        # 2 ---------------------------------------------------------------
        self.sec("Trim calibration across three grids")
        hs = ["0.032", "0.020", "0.016"]; tr = [.9928, .9610, 1.1052]; inf = [1.16, .517, .734]
        b1 = bars(tr, [r"$h=%s$" % h for h in hs], w=4.5, h=2.6, color=GOLD, fs=22, fmt="%.4f", vmax=1.3).move_to(LEFT*3.4+DOWN*.4)
        b2 = bars(inf, [r"$h=%s$" % h for h in hs], w=4.5, h=2.6, color=TEAL, fs=22, fmt="%.3f", vmax=1.4).move_to(RIGHT*3.4+DOWN*.4)
        h1 = T(r"trim $\theta^\star$ (rad)", 28, GOLD).next_to(b1, UP, .45); h2 = T(r"link infidelity ($\times10^{-6}$)", 28, TEAL).next_to(b2, UP, .45)
        self.beat("The trim is solved again on each of three FDTD grids, from thirty-two down to sixteen nanometres per cell, at thirteen ten nanometres. | "
                  "The trim phase lands near one radian on all three, | and the infidelity stays around one part in a million. | "
                  "A wavelength change of only two nanometres raises it to about two in ten thousand, so the laser must be held on its line.",
                  None, RT(2, FadeIn(b1), FadeIn(h1)), RT(2, FadeIn(b2), FadeIn(h2)), None)

        # 2b --------------------------------------------------------------
        self.sec("How sharp is the optimum?")
        ax = Axes(x_range=[1.307, 1.313, .002], y_range=[0, 3, 1], x_length=6.5, y_length=3.6, tips=False, axis_config=dict(color=MUTED, stroke_width=2)).move_to(LEFT*2.6+DOWN*.4)
        lamv = [1.308, 1.310, 1.312]
        cur = {h: [v*1e4 for v in vals] for h, vals in (("0.032", [2.16e-4, 1.16e-6, 2.68e-4]), ("0.020", [2.24e-4, 5.17e-7, 2.41e-4]), ("0.016", [2.35e-4, 7.34e-7, 2.29e-4]))}
        cc = VGroup(*[VGroup(VMobject(stroke_color=c, stroke_width=4).set_points_as_corners([ax.c2p(l, v) for l, v in zip(lamv, ys)]), *[Dot(ax.c2p(l, v), .07, color=c) for l, v in zip(lamv, ys)]) for (h, ys), c in zip(cur.items(), (GOLD, TEAL, VIO))])
        xl = VGroup(*[T("%.3f" % l, 22, MUTED).next_to(ax.c2p(l, 0), DOWN, .15) for l in lamv]); xn = T(r"wavelength ($\mu$m)", 24, MUTED).next_to(xl, DOWN, .2)
        yl = VGroup(*[T(str(k), 22, MUTED).next_to(ax.c2p(1.307, k), LEFT, .15) for k in (0, 1, 2, 3)]); yn = T(r"link infidelity ($\times10^{-4}$)", 24, MUTED).next_to(ax, UP, .3)
        lg = VGroup(*[T(r"$h=%s\,\mu$m" % h, 24, c) for h, c in zip(cur, (GOLD, TEAL, VIO))]).arrange(DOWN, aligned_edge=LEFT, buff=.2).move_to(RIGHT*4.2+UP*1.2)
        bw = card("What it means", r"$\pm 2$ nm detuning raises the infidelity from $\sim10^{-6}$ to $\sim2.5\times10^{-4}$: the pump and the pair source must be held on the design line", 4.6, CORAL, 26, 24).move_to(RIGHT*4.2+DOWN*1.4)
        self.beat("An optimum is only useful if it is not a knife edge. So the trimmed tile was also evaluated two nanometres either side of the design wavelength, on all three grids. | "
                  "On every grid the picture is the same V shape. | At thirteen ten nanometres the infidelity is about one in a million. Two nanometres away, it is two to two and a half in ten thousand, more than a hundred times worse, but still small. | "
                  "The three grids lie on top of each other, so this is a property of the design and not of the mesh. | The practical consequence is for the light source: the photon pairs must be generated close to the design line, and the filters must keep them there.",
                  RT(1.5, Create(ax), FadeIn(xl), FadeIn(xn), FadeIn(yl), FadeIn(yn)), Create(cc[0]), None, RT(2, Create(cc[1]), Create(cc[2]), FadeIn(lg)), bw)

        # 2c --------------------------------------------------------------
        self.sec("Silicon or silicon nitride?")
        hd = VGroup(*[T(r"\textbf{%s}" % s, 26, c) for s, c in (("platform", MUTED), (r"$P_\pi$", GOLD), ("settle 99\\%", BLUE_), (r"XT at 10 $\mu$m", CORAL))])
        rows = [("SOI 1310", "13.4 mW", r"19.5 $\mu$s", "$-19.2$ dB"), ("SOI 1310, trench", "11.4 mW", r"23.6 $\mu$s", "$-74.4$ dB"),
                ("SiN 1310", "87.9 mW", r"36.4 $\mu$s", "$-13.7$ dB"), ("SiN 1310, trench", "63.3 mW", r"46.2 $\mu$s", "$-69.1$ dB"), ("SiN 810, trench", "39.2 mW", r"46.2 $\mu$s", "$-69.1$ dB")]
        tb = VGroup(hd, *[VGroup(*[T(x, 26) for x in r]) for r in rows])
        xs = [-5.0, -1.4, 1.4, 4.2]
        for i, r in enumerate(tb):
            for j, c in enumerate(r): c.move_to([xs[j], 2.0-i*.62, 0], LEFT if j == 0 else ORIGIN)
        nt = card("Trade-off", r"silicon tunes with a fraction of the power; nitride has lower loss and works at 810 nm, but needs about $6\times$ the heater power", 11.5, TEAL, 28, 26).move_to(DOWN*2.55)
        self.beat("The choice of material is itself an optimisation. A finite-volume thermal model compares silicon-on-insulator with silicon nitride. | "
                  "To shift a phase by pi, a silicon heater needs about thirteen milliwatts. | A nitride heater needs almost ninety, | because the thermo-optic effect in nitride is much weaker. | "
                  "Trenches help both: they cut crosstalk by more than fifty decibels, and they even lower the power, because heat stays where it is wanted. | "
                  "So silicon is the efficient switch; nitride is the low-loss, visible-wavelength platform used for the eight-ten prototype.",
                  FadeIn(hd), FadeIn(tb[1]), FadeIn(tb[3]), None, RT(2, FadeIn(tb[2]), FadeIn(tb[4]), FadeIn(tb[5])), nt)

        # 3 ---------------------------------------------------------------
        self.sec("Path matching: a tile with the heater off")
        up = Line(LEFT*5, RIGHT*5, color=BLUE_, stroke_width=6).shift(UP*1.6)
        lo = VMobject(stroke_color=BLUE_, stroke_width=6).set_points_smoothly([[-5, .4, 0], [-1.5, .4, 0], [-.6, -.3, 0], [.6, -.3, 0], [1.5, .4, 0], [5, .4, 0]])
        amp = DoubleArrow([0, .4, 0], [0, -.3, 0], buff=0, color=GOLD, stroke_width=3, tip_length=.15)
        al = T(r"bump 1.2142 $\mu$m", 26, GOLD).next_to(amp, RIGHT, .3).shift(DOWN*.55+RIGHT*.4)
        nums = card("Fitted lengths (1310 nm SOI)", r"$L_{50}=8.584\,\mu$m, \ $L_{100}=19.403\,\mu$m, \ bump amplitude $1.2142\,\mu$m", 11, TEAL, 28, 28).move_to(DOWN*1.9)
        self.beat("A heater costs power, it heats its neighbours, and it drifts. So the better idea is to build the phase into the geometry. | "
                  "One arm is given a small outward bump, so that its extra path length provides exactly the trim phase. | "
                  "The bump is fitted by a secant search on FDTD runs, | along with the lengths for a fifty percent and a hundred percent coupler. | "
                  "The result is the passive tile: heater power zero, fidelity zero point nine nine nine seven four six.",
                  [Create(up), Create(lo)], None, [GrowFromCenter(amp), FadeIn(al)], nums, None)

        # 3b --------------------------------------------------------------
        self.sec("The same recipe at 810 nm")
        hd = VGroup(*[T(r"\textbf{%s}" % s, 26, c) for s, c in (("quantity", MUTED), ("1310 nm SOI", BLUE_), ("810 nm SiN", TEAL))])
        rows = [(r"$L_{50}$", r"8.584 $\mu$m", r"2.982 $\mu$m"), (r"$L_{100}$", r"19.403 $\mu$m", r"11.687 $\mu$m"), ("bump", r"1.2142 $\mu$m", r"1.0671 $\mu$m"),
                ("zero-trim fidelity", "0.999746", "0.999690"), ("FDTD run time", "481.5 s", "865.2 s")]
        tb = VGroup(hd, *[VGroup(*[T(x, 26) for x in r]) for r in rows]); xs = [-5.2, -.4, 3.4]
        for i, r in enumerate(tb):
            for j, c in enumerate(r): c.move_to([xs[j], 2.1-i*.62, 0], LEFT if j == 0 else ORIGIN)
        sn = card("810 nm coupler check", r"$L_c=3\,\mu$m: cross 0.4956 / 0.5016 / 0.5077 ; $|S|^2\approx0.9991$", 11, GOLD, 26, 26).move_to(DOWN*2.5)
        self.beat("The same optimisation was repeated for the cheaper silicon nitride platform at eight hundred ten nanometres, the wavelength of the room-temperature prototype. | "
                  "Nitride confines light more weakly, so the couplers are shorter: three micrometres for a fifty-fifty split instead of eight and a half. | "
                  "The path-matching bump is fitted the same way, by a secant search, and comes out at one point zero seven micrometres. | "
                  "The passive nitride tile reaches a zero-trim fidelity of zero point nine nine nine six nine, almost identical to silicon. | "
                  "And the short coupler stays close to fifty-fifty, with almost no light lost.",
                  FadeIn(hd), [FadeIn(tb[1]), FadeIn(tb[2])], FadeIn(tb[3]), [FadeIn(tb[4]), FadeIn(tb[5])], sn)

        # 4 ---------------------------------------------------------------
        self.sec("Heat, crosstalk and corner sensitivities")
        th = bars([19.2, 74.4], [r"untrenched", r"air trench"], w=4, h=2.6, color=CORAL, fs=24, fmt="%.1f").move_to(LEFT*3.8+DOWN*.5)
        thh = T(r"SOI heater crosstalk at 10 $\mu$m ($-$dB)", 26, CORAL).next_to(th, UP, .45)
        sv = card("FDTD corner sensitivities", r"$\partial\theta/\partial w=+0.0011$ rad/nm \\ $\partial\theta/\partial n=-1.704$ rad per unit $\Delta n$", 5.2, GOLD, 28, 28).move_to(RIGHT*3.4+UP*.7)
        st = card("Settling", r"SOI heater: 99\% settled in 19.5 $\mu$s (23.6 $\mu$s trenched) \textrightarrow{} reconfiguration is slow", 5.2, MUTED, 28, 26).move_to(RIGHT*3.4+DOWN*1.7)
        self.beat("Where heaters remain, in the switch, they talk to each other through heat. A two-dimensional thermal model shows ten micrometres away a neighbour feels minus nineteen decibels of its heat. | "
                  "Cutting air trenches beside the heater drops that to minus seventy-four decibels. | "
                  "The same runs give the sensitivities that matter for yield: a nanometre of width shifts the phase by about a thousandth of a radian, while a change in index is far more dangerous. | "
                  "And heaters are slow: about twenty microseconds to settle, so the thermal switch is for configuration, not for every photon.",
                  [FadeIn(th[0]), FadeIn(thh)], FadeIn(th[1]), sv, st)

        # 5 ---------------------------------------------------------------
        self.sec("Yield: sixteen chiplets at once")
        y = [0.0, .2, 0.0, .2, 94.6]
        yb = bars(y, list("ABCDE"), w=6, h=3.2, color=LIME, fs=26, fmt="%.1f\\%%", vmax=100).move_to(LEFT*2.8+DOWN*.4)
        yh = T(r"ensemble yield, 500 Monte Carlo ensembles", 26, LIME).next_to(yb, UP, .4)
        lg = VGroup(*[T(s, 24, w=5) for s in (r"A: fixed tile, no trench, open-loop spiral", r"B: fixed tile, trench, spiral PLL",
                                              r"C: tunable MZI, no trench, PLL", r"D: tunable MZI, trench, PLL", r"\textbf{E: D + active $<0.4$ ps fibre timing lock}")]).arrange(DOWN, aligned_edge=LEFT, buff=.25).move_to(RIGHT*3.9+DOWN*.2)
        self.beat("One good tile is not a machine. A Monte Carlo study builds sixteen chiplets, two hundred fifty-six lanes, five hundred times over, with thermal crosstalk and an hour of drift. | "
                  "Configurations A to D try fixed or tunable tiles, with or without trenches. | Every one of them yields almost nothing: zero to two tenths of a percent. | "
                  "The killer is not the tiles. It is timing between chiplets. Add an active fibre timing lock, better than four tenths of a picosecond, | and yield jumps to ninety-four point six percent.",
                  None, lg, RT(2, *[FadeIn(b) for b in yb[:4]], FadeIn(yh)), None, RT(1.5, GrowFromEdge(yb[4], DOWN)))

        sm = card("Seam visibility (worst seam, 5th percentile)", r"about 0.91 to 0.92 for A to D; 0.990 with the timing lock (E)", 11, LIME, 26, 26).move_to(DOWN*3.15)
        self.beat("Why does timing matter so much? Photons from two chiplets must arrive at the same time to interfere. | Without the lock, the worst seam in a bad ensemble has a visibility of only about nought point nine one. With the lock it is nought point nine nine. | "
                  "That one number, seam visibility, decides whether sixteen chips behave like one machine.",
                  None, [FadeOut(lg), sm], None)

        # 6 ---------------------------------------------------------------
        self.sec("The loss budget")
        arch = [("grid today", [("detector", 6.60), ("chip-fibre", 5.38), ("couplers", .12), ("guides", .09), ("delay", .04)], 11.84),
                ("PG-OCS target", [("chip-fibre", 4.50), ("OCS", 2.90), ("detector", 2.00), ("couplers", .06), ("delay", .04), ("cross", .03)], 9.25),
                ("PG-OCS SiN", [("OCS", 2.90), ("detector", 2.00), ("SiN spiral", 1.71), ("couplers", .06), ("cross", .03)], 6.55)]
        cmap = {"detector": CORAL, "chip-fibre": BLUE_, "OCS": VIO, "SiN spiral": TEAL, "couplers": GOLD, "guides": LIME, "delay": MUTED, "cross": "#F29BC3"}
        xs = [-4.6, -2.2, .2]; G = VGroup()
        for (n, parts, tot), x in zip(arch, xs):
            s = stack(parts, x, scale=.36, cols=[cmap[p] for p, _ in parts])
            G.add(VGroup(s, T(n, 22, MUTED).next_to([x, -2.6, 0], DOWN, .15), T(r"%.2f\%%" % tot, 26).next_to(s, UP, .12)))
        leg = VGroup(*[VGroup(Square(.22, fill_color=c, fill_opacity=1, stroke_width=0), T(k, 22)).arrange(RIGHT, buff=.15) for k, c in list(cmap.items())[:4]]).arrange(DOWN, aligned_edge=LEFT, buff=.2).move_to(RIGHT*2.6+UP*1.2)
        self.beat("Finally, the number that decides everything: the probability that one link photon is lost on its way through the machine. | "
                  "On today's grid architecture it is eleven point eight four percent. Most of it is not on the chip at all: six point six percent in the detector, and five point four at the chip-to-fibre interface. | "
                  "The target architecture with a projective-geometry switch brings it to nine point two five. | And a silicon nitride version, with an on-chip spiral delay instead of fibre, to six point five five percent.",
                  leg, FadeIn(G[0]), FadeIn(G[1]), FadeIn(G[2]))
        pr = card("810 nm room-temperature prototype", r"link photon loss 65.53\%: Si-SPAD 38\%, edge couplers 30.8\%. Cheap to build, far from fault tolerant", 3.2, CORAL, 26, 24).move_to(RIGHT*4.3+DOWN*1.3)
        self.beat("For contrast, the cheap eight-hundred-ten nanometre prototype that one could build for under twenty thousand dollars loses sixty-five percent of its link photons, mostly in room-temperature detectors and edge couplers. | "
                  "It is a demonstrator of the logic, not a fault-tolerant machine, and it is important to say so plainly. The on-chip parts, the couplers and crossings, are a fraction of a percent in every column. Design work on the tiles is no longer the bottleneck; packaging and detection are.",
                  pr, None)

        # 7 ---------------------------------------------------------------
        self.sec("From corners to logical failure")
        hd = VGroup(*[T(r"\textbf{%s}" % s, 24, c) for s, c in (("regime", MUTED), ("Steane", GOLD), ("surface 5", BLUE_), ("surface 7", TEAL), ("bicycle", VIO))])
        rows = [("target: $V=0.9995$, 1\\% loss, trim", "0.0080", "0.0000", "0.0000", "0.0000"), ("realistic: $V=0.995$, $3\\sigma$+trim", "0.0240", "0.0000", "0.0040", "0.0040"),
                ("pessimistic + trim, $V=0.990$", "0.0360", "0.0080", "0.0160", "0.0800"), ("pessimistic, untrimmed, $V=0.985$", "0.0720", "0.0560", "0.1040", "0.6920")]
        tb = VGroup(hd, *[VGroup(*[T(x, 24) for x in r]) for r in rows]); xs = [-6.4, 1.0, 2.9, 4.7, 6.3]
        for i, r in enumerate(tb):
            for j, c in enumerate(r): c.move_to([xs[j], 1.9-i*.7, 0], LEFT if j == 0 else ORIGIN)
        hl = SurroundingRectangle(tb[4][4], color=CORAL, buff=.1)
        cm = card("Reading the table", r"logical failure rates from a circuit-level BP+OSD-2 decoder, with tile errors taken from the FDTD corners", 11.5, MUTED, 26, 26).move_to(DOWN*2.6)
        self.beat("The last step of optimisation is to ask what the corners mean for the error-corrected machine. The FDTD corners were fed into a circuit-level decoder, for four codes. | "
                  "In the target regime the surface codes and the bivariate bicycle code see no failures at all in the sample, and the small Steane code fails eight times in a thousand. | "
                  "With realistic foundry variation and trim, failures stay at a few in a thousand. | Even the pessimistic corner with trim is survivable for the surface codes. | "
                  "But leave the pessimistic tile untrimmed, with poorer indistinguishability, and the bicycle code fails sixty-nine percent of the time. | The trim is not a refinement. It is what makes the code work.",
                  FadeIn(hd), FadeIn(tb[1]), FadeIn(tb[2]), FadeIn(tb[3]), [FadeIn(tb[4]), Create(hl)], cm)

        # 8 ---------------------------------------------------------------
        self.sec("Two temperatures: the split-T idea")
        bb = bars([23.45, 19.6, 13.8], ["demonstrated", "aspirational A", "aspirational B"], w=6, h=3, color=TEAL, fs=22, fmt="%.2f\\%%").move_to(LEFT*2.8+DOWN*.5)
        bh = T(r"end-to-end photon loss, split-T", 26, TEAL).next_to(bb, UP, .4)
        sc = card("Split-T", r"the SiN photonics stays at 300 K; only the SNSPD detectors sit at 2 K. aspirational figures 9.75\% and 3.25\% give 19.6\% and 13.8\% end to end", 4.8, GOLD, 26, 24).move_to(RIGHT*4.1+UP*.2)
        self.beat("One more design lever is temperature. In the split-T architecture the nitride photonics runs at room temperature, and only the superconducting detectors are cooled to two kelvin. | "
                  "With today's demonstrated parts, the end-to-end loss of that arrangement is twenty-three and a half percent. | "
                  "With aspirational parts it could fall to nineteen point six, or thirteen point eight percent. These are budgets, not measurements of a PRAMATRA system.",
                  sc, RT(2, FadeIn(bh), FadeIn(bb[0])), RT(2, FadeIn(bb[1]), FadeIn(bb[2])))

        self.sec("Every delay loop costs light")
        lb = bars([13.8, 22.9, 13.9, 23.0], ["edge, 1 loop", "edge, 3 loops", "inner, 1 loop", "inner, 3 loops"], w=7, h=3, color=CORAL, fs=22, fmt="%.1f\\%%").move_to(LEFT*1.8+DOWN*.5)
        lh = T(r"read-photon loss by site and number of delay loops", 26, CORAL).next_to(lb, UP, .4)
        lc = card("Why", r"each extra loop adds another chip-fibre crossing: 5.38\% becomes 15.28\%", 3.6, GOLD, 26, 24).move_to(RIGHT*4.7+DOWN*.3)
        self.beat("One more budget shows why the controller must be fast. A photon that waits in one fibre delay loop loses about fourteen percent on its way to the read detector. | "
                  "Make it wait in three loops and the loss climbs to twenty-three percent, | because every loop means leaving the chip and coming back, and the chip-to-fibre interface is the most expensive step. | Inner sites pay only a little more than edge sites, seven hundredths of a percent for the crossings.",
                  None, RT(2, FadeIn(lh), FadeIn(lb[0]), FadeIn(lb[2])), [FadeIn(lb[1]), FadeIn(lb[3])], lc)

        self.closing("So, part six in four lines. | The single trim phase is optimised over all eight outcomes, and it is stable across grids. | "
                     "Path matching makes the link tile passive, with the heater off. | Yield across sixteen chiplets is set by timing: ninety-four point six percent only with a sub-picosecond lock. | "
                     "And loss per photon is dominated by detectors and fibre coupling, from eleven point eight down to six and a half percent in simulation.",
                     r"trim over all 8 outcomes: $\theta^\star\approx1$ rad, infidelity $\sim10^{-6}$",
                     r"path-matched passive tile: zero heater power, $F=0.999746$",
                     r"16-chiplet yield $0$--$0.2\%$ $\to$ $94.6\%$ with $<0.4$ ps timing lock",
                     r"photon loss $11.84\% \to 9.25\% \to 6.55\%$, mostly off-chip")
