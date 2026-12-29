from common import *

TOT = [500, 1900, 3450, 8250, 8750, 10150, 10850, 18250, 19350]
PARTS = ["What PRAMATRA is", "Light as qubits", "Entanglement", "The PIC ASIC", "FDTD of the PIC", "Design and optimisation", "Compiler and transpiler", "Control and the clock",
         "QASM IDE and studio", "Shor's algorithm", "Debug and verification", "Error correction", "Optical switches", "Scale-out", "Limits", "Assembly"]

def lab(s, m, d=DOWN, fs=20, w=2.3):
    return T(s, fs, MUTED, w=w).next_to(m, d, .12)

class S16(Talk):
    num, title, sub = 16, "Assembling a PRAMATRA QPU", "component by component, then the whole film in one view"
    def role(self, head, body, color=GOLD):
        c = card(head, body, 12.3, color, 24, 24).to_edge(DOWN, buff=.15)
        a = [FadeIn(c, shift=UP*.1)] + ([FadeOut(self.rc)] if getattr(self, "rc", None) else [])
        self.rc = c; return a
    def cost(self, i):
        t = T(r"Phase-1A running total: \textbf{\$%s}" % "{:,}".format(TOT[i]), 26, GOLD).to_corner(UR, buff=.35)
        a = [FadeIn(t)] + ([FadeOut(self.ct)] if getattr(self, "ct", None) else [])
        self.ct = t; return a
    def construct(self):
        self.opening("Part sixteen, the last part. | We now assemble the first PRAMATRA bench machine, component by component, in the order the hardware plan gives. "
                     "This is the Phase one A demonstrator: room temperature, eight hundred ten nanometres, and a budget under twenty thousand dollars. "
                     "It is a priced plan; none of it has been bought or built.")

        self.sec("Building the Phase-1A bench")
        # 1. optical table
        tb = Rectangle(width=12.8, height=4.4, stroke_color=MUTED, stroke_width=2, fill_color=PANEL, fill_opacity=.55).move_to(UP*.0)
        holes = VGroup(*[Dot([-6.0+x*.6, -2.0+y*.5, 0], radius=.025, color=MUTED, fill_opacity=.5) for x in range(21) for y in range(9)])
        stage = VGroup(*[Rectangle(width=.5, height=.3, stroke_color=INK, stroke_width=1.5).move_to([-1.15, .9, 0]+UP*.12*i) for i in range(3)])
        tec = Rectangle(width=1.9, height=.18, fill_color=CORAL, fill_opacity=.8, stroke_width=0).move_to([0, -.12, 0])
        l1 = T(r"TEC + PID, V-groove stage \$500", 20, MUTED).next_to(tec, RIGHT, .2)
        self.beat("Everything starts with a flat, quiet surface. | Step one: a six hundred by nine hundred millimetre optical breadboard, | "
                  "a three axis V groove stage to bring fibres to the chip edge, and a Peltier thermo electric cooler under PID control to hold the chip at one temperature. "
                  "Five hundred dollars.", None, [FadeIn(tb), FadeIn(holes)], [FadeIn(stage), FadeIn(tec), FadeIn(l1)] + self.cost(0) +
                  self.role("1. Optical table and TEC: \\$500", r"a stable platform; the TEC holds the chip's phases still, because every heater phase drifts with temperature."))
        self.beat("Why this order? | Each part is aligned to the one before it, so the build starts with what everything else is bolted to, "
                  "then follows the light: the laser, the crystal, the chip, the fibre, | and only then the electronics that read and steer it.", None, None)
        # 2. pump laser
        las = VGroup(Rectangle(width=1.3, height=.6, fill_color=VIO, fill_opacity=.35, stroke_color=VIO), T("405 nm", 20)).move_to([-5.4, 1.1, 0])
        l2 = lab(r"pump laser \$1,400", las, UP)
        self.beat("Step two: the pump. | A four hundred five nanometre, volume holographic grating stabilised diode laser, forty to one hundred milliwatts, with linewidth below one megahertz, on its own cooler. "
                  "Its violet photons are the raw material for every qubit. One thousand four hundred dollars.", None,
                  [FadeIn(las), FadeIn(l2)] + self.cost(1) + self.role("2. Pump laser: \\$1,400", r"405 nm CW diode, 40--100 mW, $<$1 MHz linewidth; supplies the photons that the crystal splits into pairs.", VIO))
        # 3. pair source
        oven = DashedVMobject(Rectangle(width=1.3, height=.6, color=TEAL)).move_to([-3.5, 1.1, 0])
        xtal = Rectangle(width=.9, height=.25, fill_color=TEAL, fill_opacity=.8, stroke_width=0).move_to(oven)
        filt = Line([-2.55, .8, 0], [-2.55, 1.4, 0], color=LIME, stroke_width=6)
        beam = Line(las.get_right(), xtal.get_left(), color=VIO, stroke_width=4)
        beam2 = Line(xtal.get_right(), filt.get_center(), color=CORAL, stroke_width=4)
        l3 = lab(r"ppKTP pair source \$1,550", oven)
        self.beat("Step three: the pair source. | A ten millimetre type two periodically poled K T P crystal in an oven. "
                  "One violet photon in, two eight hundred ten nanometre photons out, in a process called spontaneous parametric down conversion. | "
                  "Dichroic mirrors remove the pump and three nanometre bandpass filters clean the spectrum. One thousand five hundred fifty dollars.",
                  [FadeIn(oven), FadeIn(xtal), FadeIn(l3)] + self.cost(2) + self.role("3. Pair source: \\$1,550", r"Type-II ppKTP, 10 mm, 405 $\to$ 810 + 810 nm, with oven, dichroics, 3 nm filters and PM collimators.", TEAL),
                  [Create(beam), Create(beam2), FadeIn(filt)])
        # 4. PIC
        pic = Square(1.7, stroke_color=GOLD, stroke_width=3, fill_color=BG, fill_opacity=1).move_to([0, .9, 0])
        ch = chip(4, 4, .32).move_to(pic)
        vg = Triangle(color=GOLD, fill_opacity=.6).scale(.12).rotate(-PI/2).next_to(pic, LEFT, 0)
        fib1 = CubicBezier(filt.get_center(), filt.get_center()+RIGHT*.6, vg.get_left()+LEFT*.6+UP*.0, vg.get_left(), color=BLUE_, stroke_width=3)
        l4 = lab(r"PIC die \$4,800", pic, UP)
        self.beat("Step four, the heart of it: the photonic chip. | A five by five millimetre passive silicon nitride die with titanium nitride heaters, from a multi project wafer run, "
                  "carrying the Benes switch, the link tile, the Grice tile and the phase change memory cells designed in parts four to six. | "
                  "A fibre is glued into a V groove at its edge. The die is listed at four thousand eight hundred dollars.", None,
                  [FadeIn(pic), FadeIn(ch), FadeIn(l4)] + self.cost(3) + self.role("4. PIC: \\$4,800", r"5x5 mm SiN + TiN MPW die: Benes OCS, link tile, Grice tile, PCM, V-groove fibre attach. Lives on the TEC.", GOLD),
                  [FadeIn(vg), Create(fib1)])
        self.beat("Attaching that fibre is the most delicate step of the whole build. | The three axis stage walks the fibre across the facet while a detector watches the transmitted power, "
                  "and the glue is cured only at the peak. | Every tenth of a decibel lost here is lost by every photon of every experiment.", None, Indicate(vg, color=GOLD), None)
        # 5. fibre
        coil = VGroup(*[Circle(r, color=BLUE_, stroke_width=2.5) for r in (.3, .38, .46)]).move_to([2.6, 1.0, 0])
        fib2 = Line(pic.get_right(), coil.get_left(), color=BLUE_, stroke_width=3)
        l5 = lab(r"delay coils \$500", coil)
        self.beat("Step five: fibre. | Polarisation maintaining fibre wound into delay coils of ten to forty nanoseconds, | "
                  "which hold one photon while the controller decides what to do with its partner. Connectors, polarisation paddles and a two by two fibre beam splitter complete the set, for five hundred dollars.",
                  None, [Create(fib2), FadeIn(coil), FadeIn(l5)] + self.cost(4) + self.role("5. Fibre: \\$500", r"PM780-HP delay coils (10--40 ns), FC/APC connectors, paddles, a 2x2 fibre beam splitter: the delay loops of the lanes.", BLUE_), None)
        # 6. EOM
        eom = VGroup(Rectangle(width=1.1, height=.45, fill_color=CORAL, fill_opacity=.35, stroke_color=CORAL), T("LN", 20)).move_to([4.6, 1.0, 0])
        rf = FunctionGraph(lambda x: .08*math.sin(12*x), x_range=[-.4, .4], color=CORAL).next_to(eom, UP, .1)
        fib3 = Line(coil.get_right(), eom.get_left(), color=BLUE_, stroke_width=3)
        l6 = lab(r"fast EO modulator \$1,400", eom, DOWN, w=2.0)
        self.beat("Step six: a fast electro optic phase modulator, | a lithium niobate device at eight hundred ten nanometres with its R F driver. "
                  "The on chip heaters take microseconds; this modulator changes the phase in nanoseconds, | so measurement results can steer the next photon. One thousand four hundred dollars.",
                  [Create(fib3), FadeIn(eom)], [FadeIn(rf), FadeIn(l6)] + self.cost(5) + self.role("6. Off-chip fast EO: \\$1,400", r"810 nm LiNbO$_3$ phase modulator + RF driver: nanosecond feed-forward that the slow TiN heaters cannot give.", CORAL), None)
        # 7. DACs
        dac = VGroup(*[VGroup(Rectangle(width=1.0, height=.55, fill_color=TEAL, fill_opacity=.25, stroke_color=TEAL), T("DAC", 20)) for _ in range(2)]).arrange(RIGHT, buff=.2).move_to([-3.2, -1.45, 0])
        wires = VGroup(*[Line(dac.get_right()+UP*(.15-.1*i), [-.6+.3*i, .05, 0], color=TEAL, stroke_width=1.5) for i in range(4)])
        l7 = lab(r"2x DAC81416, 32 ch, 16 bit, \$700", dac, DOWN, w=3.2)
        self.beat("Step seven: the phase shifter drivers. | Two Texas Instruments D A C eight one four one six boards give thirty two channels at sixteen bits, | "
                  "one per heater on the chip, so each phase can be set on a grid of two pi over sixty five thousand five hundred thirty six. Seven hundred dollars.",
                  [FadeIn(dac)] + self.cost(6), [Create(wires), FadeIn(l7)] + self.role("7. Phase-shifter DACs: \\$700", r"2x TI DAC81416, 32 channels at 16 bits: they set every MZI and phase tile on the chip.", TEAL), None)
        # 8. SPADs
        sp = VGroup(*[Square(.36, fill_color=LIME, fill_opacity=.7, stroke_color=INK, stroke_width=1) for _ in range(4)]).arrange(RIGHT, buff=.12).move_to([4.6, -.6, 0])
        fib4 = Line(eom.get_bottom(), sp.get_top(), color=BLUE_, stroke_width=3)
        l8 = lab(r"4 Si-SPADs \$7,400", sp, LEFT, w=1.6)
        self.beat("Step eight, the most expensive line: | four silicon single photon avalanche diodes. Sixty two percent detection efficiency, under sixty picoseconds of jitter, under two hundred dark counts a second, "
                  "and no cryostat at this wavelength. | Seven thousand four hundred dollars, more than a third of the budget.",
                  None, [Create(fib4), FadeIn(sp, lag_ratio=.2), FadeIn(l8)] + self.cost(7) + self.role("8. Detectors: \\$7,400", r"4 Si-SPADs, 62\% QE, $<$60 ps jitter, $<$200 cps dark, room temperature. A click is a measurement result.", LIME), None)
        # 9. FPGA
        fp = VGroup(Rectangle(width=2.3, height=.75, fill_color=BLUE_, fill_opacity=.25, stroke_color=BLUE_), T("FPGA + TDC", 22)).move_to([1.3, -1.45, 0])
        l9 = lab(r"Kintex-7 / Zynq, TDC $<$80 ps, \$1,100", fp, DOWN, w=3.4)
        w1 = DashedLine(sp.get_bottom(), fp.get_right()+UP*.1, color=LIME, stroke_width=2)
        w2 = DashedLine(fp.get_left(), dac.get_right()+DOWN*.15, color=BLUE_, stroke_width=2)
        w3 = DashedLine(fp.get_top()+RIGHT*.8, eom.get_left()+DOWN*.15, color=CORAL, stroke_width=2)
        self.beat("Step nine closes the loop: | an FPGA board with a carry chain time to digital converter better than eighty picoseconds. "
                  "It runs the PRAMATRA state machine and plays back the dot q p u e event files from the compiler. | "
                  "Clicks go in; heater settings and modulator kicks come out. One thousand one hundred dollars.",
                  [FadeIn(fp), FadeIn(l9)] + self.cost(8) + self.role("9. FPGA + TDC: \\$1,100", r"Kintex-7 / Zynq: carry-chain TDC, PRAMATRA FSM, .qpue playback, feed-forward to DACs and EOM.", BLUE_),
                  [Create(w1), Create(w2), Create(w3)])
        self.beat("That is the whole bench: | nineteen thousand three hundred fifty dollars, six hundred fifty dollars under the twenty thousand dollar budget.", None, Indicate(self.ct, color=GOLD))

        self.beat("Where does the money go? | The four detectors are thirty eight percent of the bench, and the chip a quarter. "
                  "Everything else, the laser, the crystal, the modulator, the fibre, the electronics and the table, shares the remaining thirty seven percent.",
                  None, [Indicate(sp, color=GOLD), Indicate(pic, color=GOLD)])
        # photon path
        self.chap.append((self.now, "Following one photon pair"))
        path = VMobject().set_points_as_corners([las.get_right(), xtal.get_center(), filt.get_center()])
        ph = Dot(color=VIO, radius=.1).move_to(las.get_right())
        self.beat("Now let us follow one event through the machine. | A violet pump photon leaves the laser and enters the crystal.", FadeIn(ph), MoveAlongPath(ph, path, run_time=2))
        pr = VGroup(Dot(color=CORAL, radius=.09), Dot(color=CORAL, radius=.09)).arrange(DOWN, buff=.1).move_to(filt)
        self.beat("It splits into a pair at eight hundred ten nanometres. | The pair passes the filter and enters the fibre, | then the V groove and the chip, where the link and Grice tiles interfere it with others.",
                  [FadeOut(ph), FadeIn(pr)], MoveAlongPath(pr, fib1, run_time=2), pr.animate.move_to(ch.get_center()))
        self.beat("It leaves through fibre, waits in the delay coil, | gets its phase from the modulator, | and arrives at the detectors.",
                  MoveAlongPath(pr, VMobject().set_points_as_corners([pic.get_right(), coil.get_center()]), run_time=1.5),
                  pr.animate.move_to(eom.get_center()), pr.animate.move_to(sp.get_center()))
        fl = [Flash(s, color=LIME) for s in sp[1:3]]
        self.beat("Click, click. | The time to digital converter stamps the clicks, the state machine updates the Pauli frame, | "
                  "and new phases go out to the heaters and the modulator, ready for the next photon. That loop, measure and steer, is the one way quantum computer of part eight in miniature.",
                  [FadeOut(pr), *fl], [ShowPassingFlash(w1.copy().set_stroke(LIME, 5), time_width=.5), ShowPassingFlash(w2.copy().set_stroke(GOLD, 5), time_width=.5)],
                  [ShowPassingFlash(w3.copy().set_stroke(CORAL, 5), time_width=.5), Indicate(pic, color=GOLD)])
        k = card("What Phase-1A can show", r"link loss 65.5\% allows only a \textbf{2-photon} demonstration: HOM, the link tile, CHSH. Not a qubit register.", 12.3, CORAL, 24, 24).to_edge(DOWN, buff=.15)
        self.beat("And let me be exact about what this bench can show. | With sixty five and a half percent link loss, it can demonstrate two photon interference, the link tile, and a Bell test. "
                  "It is a validation of the chip, not a quantum register.", None, [FadeOut(self.rc), FadeIn(k)])

        # Phase-1B
        self.sec("Phase-1B and the long road")
        items = [(r"mode-locked pump, 80 MHz, 150 fs, SHG (purity $>$95\%)", "\\$55,000"), ("2nd ppKTP source + $<$50 fs HOM delay", "\\$3,500"),
                 ("12 more Si-SPADs (16 in all)", "\\$26,400"), ("pseudo-PNR splitters + TDC channels", "\\$10,100")]
        rows = VGroup(*[VGroup(T(a, 26, w=8.2), T(b, 26, GOLD)).arrange(RIGHT, buff=.5) for a, b in items])
        for r in rows: r[1].move_to([4.6, r.get_center()[1], 0])
        rows.arrange(DOWN, buff=.35, aligned_edge=LEFT).move_to(UP*.8)
        for r in rows: r[1].move_to([4.9, r[1].get_center()[1], 0])
        tot = T(r"Phase-1B: \textbf{+\$95,000}, cumulative \textbf{\$114,350}", 30, GOLD).next_to(rows, DOWN, .6)
        self.beat("To go from two photons to four, from independent sources, Phase one B adds ninety five thousand dollars. | "
                  "A mode locked femtosecond pump makes the photons pure enough to interfere, | a second crystal with a fine delay stage gives a second pair, "
                  "twelve more detectors make sixteen, | and splitter networks give a pseudo photon number resolving detector for the Grice tile.",
                  None, rows[0], [FadeIn(rows[1]), FadeIn(rows[2])], [FadeIn(rows[3]), FadeIn(tot)])
        self.beat("Why spend so much more? | Two photons from one crystal show that the chip interferes light correctly. "
                  "Four photons from two independent crystals are the first test of the real primitive, fusion between separately made states, | "
                  "and that only works if the photons are pure and arrive within a small fraction of their own length, which is what the femtosecond pump and the delay stage buy.", None, Indicate(rows[0], color=GOLD), Indicate(rows[1], color=GOLD))
        ft = card("Beyond the BOM: the fault-tolerance path (described, not priced)", r"1310 nm; 2 K PNR SNSPDs (waveguide loss 2.0\%); Er:TFLN emitters; 1 GHz FPGA; 7 nm decoder ASIC; Palomar OCS. A 4-phase roadmap, 2027--2030+.", 12.3, VIO, 24, 24).to_edge(DOWN, buff=.25)
        self.beat("After that, the sources describe but do not price the road to fault tolerance: | thirteen ten nanometre photonics, superconducting photon counting detectors at two kelvin, erbium emitters, "
                  "a one gigahertz controller, a seven nanometre decoder chip and the Palomar switch, on a four phase road map from twenty twenty seven onward.", None, ft)

        # the whole film
        self.sec("The whole film in one view")
        cells = VGroup(*[box(T(r"\textbf{%d} %s" % (i+1, p), 22, w=2.6), PAL[i % len(PAL)], buff=.15) for i, p in enumerate(PARTS)])
        for c in cells: c[0].stretch_to_fit_width(3.0).stretch_to_fit_height(.85)
        cells.arrange_in_grid(4, 4, buff=(.25, .3)).move_to(DOWN*.25)
        self.beat("Let us end by looking back at the whole film, laid out like the four by four chip it describes. | "
                  "We began with what PRAMATRA is, light as qubits, entanglement, and the chip itself, | then the F D T D that tests every tile, design and optimisation, the compiler and the clock.",
                  None, FadeIn(cells[:4], lag_ratio=.2), FadeIn(cells[4:8], lag_ratio=.2))
        self.beat("Then the studio, Shor's algorithm, debugging and error correction. | Then the optical switches, scale out, the honest limits, | and this assembly.",
                  FadeIn(cells[8:12], lag_ratio=.2), FadeIn(cells[12:15], lag_ratio=.2), FadeIn(cells[15]))
        links = VGroup(*[Line(cells[i].get_right(), cells[i+1].get_left(), color=MUTED, stroke_width=2) for i in range(15) if i % 4 != 3] +
                       [Line(cells[i].get_bottom(), cells[i+4].get_top(), color=MUTED, stroke_width=2) for i in range(12)])
        self.beat("Each part is a site, and the ideas are the links between them: | the field solver feeds the compiler's tiles, the compiler feeds the clock, the clock feeds the switch, and the switch feeds scale out.",
                  None, Create(links, lag_ratio=.05, run_time=2.5))
        self.beat("Look at the bottom row. | Part fifteen is there on purpose: the list of gaps is as much a part of the design as the switch or the code, "
                  "because it says which experiment must come next.", Indicate(cells[12:16], color=CORAL), None)
        self.beat("And the two most important parts, five and fourteen, light up now: | the field solver that says each tile works, and the scale out study that says what many tiles can and cannot do together.",
                  [Indicate(cells[4], color=GOLD)], Indicate(cells[13], color=GOLD))
        msg = T(r"\textbf{A complete design in simulation. Not yet a machine.}", 32, GOLD).to_edge(DOWN, buff=.15)
        self.play(cells.animate.shift(UP*.25), links.animate.shift(UP*.25), run_time=.5)
        self.beat("What PRAMATRA is today is a complete design, verified in simulation from Maxwell's equations to Shor's algorithm. | "
                  "It is not yet a machine. The next sentence of this story has to be written on a bench, with real photons.", None, msg)

        self.closing("To remember from the whole film. | A one way photonic QPU on a four by four chip, designed and checked from the field solver up. | "
                     "The F D T D and the scale out study say where it works and where it breaks: seams, loss and sign errors. | "
                     "The first bench costs nineteen thousand three hundred fifty dollars, in nine components. | And every number in this film is a simulation, waiting for an experiment.",
                     r"PRAMATRA: a measurement-based photonic QPU on a 4x4 chip, designed end to end.",
                     r"FDTD and scale-out show where it breaks: seams, loss, sign errors.",
                     r"Phase-1A bench: 9 components, \$19,350, a 2-photon demo.",
                     r"Everything is simulation; the next step is the bench.")
