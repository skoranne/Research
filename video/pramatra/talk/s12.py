from common import *
import csv

def lineplot(ax, xs, ys, c, r=.06):
    pts = [ax.c2p(x, y) for x, y in zip(xs, ys)]
    return VGroup(VMobject(stroke_color=c, stroke_width=4).set_points_as_corners(pts), *[Dot(p, r, color=c) for p in pts])

class S12(Talk):
    num, title, sub = 12, "Quantum error correction", "surface codes, loss and sign errors, thresholds, decoders"
    def construct(self):
        self.opening("Part twelve. Every physical qubit in PRAMATRA is a photon that can be lost, or pick up a wrong sign. "
                     "Error correction is how many imperfect photons together protect one good logical qubit. In this part we see how that works, "
                     "where the threshold lies for this chip, and how far today's numbers are from it.")

        # ---------------- 1
        self.sec("Redundancy and syndromes")
        S = .95
        data = {(i, j): np.array([(j-1)*S*2, (1-i)*S*2, 0])+LEFT*2.2+DOWN*.3 for i in range(3) for j in range(3)}
        dq = VGroup(*[Circle(.22, stroke_color=INK, stroke_width=2, fill_color=PANEL, fill_opacity=1).move_to(p) for p in data.values()])
        for c in dq: c.isdot = True
        keys = list(data)
        plaq = VGroup()
        for i in range(2):
            for j in range(2):
                ctr = (data[(i, j)]+data[(i+1, j+1)])/2
                plaq.add(Square(S*2, stroke_width=0, fill_color=BLUE_ if (i+j) % 2 == 0 else CORAL, fill_opacity=.35).move_to(ctr))
        lines = VGroup(*[Line(data[(i, j)], data[(i, j+1)], color=MUTED) for i in range(3) for j in range(2)] + [Line(data[(i, j)], data[(i+1, j)], color=MUTED) for i in range(2) for j in range(3)])
        lat = VGroup(plaq, lines, dq)
        lg = col(T(r"\textbf{distance-3 surface code}", 28, GOLD), T(r"9 data qubits (circles)", 26), T(r"blue checks: $X$-parity, red: $Z$-parity", 26), T(r"a check only reports a parity, never the data", 24, MUTED, w=4.6), buff=.28).move_to(RIGHT*4.0+UP*.5)
        self.beat("The idea of error correction is older than quantum computing: store one bit redundantly and check parities. | "
                  "The surface code arranges data qubits on a grid. Here is the smallest useful one, distance three, with nine data qubits. | "
                  "Between them sit parity checks. Blue squares check one kind of parity, red squares the other. | "
                  "The key trick is that a check measures only a parity of its neighbours, so it learns about errors without learning the stored state.",
                  None, [FadeIn(lines), FadeIn(dq), FadeIn(lg[0]), FadeIn(lg[1])], [FadeIn(plaq), FadeIn(lg[2])], FadeIn(lg[3]))
        e = dq[4]
        self.beat("Now put an error on the middle qubit. | The checks that touch it flip their outcome; these lit checks are the syndrome. "
                  "| A decoder takes the pattern of lit checks and guesses the most likely error behind it, | and the correction is applied in the Pauli frame, in software, at no optical cost.",
                  e.animate.set_fill(CORAL, 1), [p.animate.set_fill(GOLD, .8) for p in plaq], Indicate(e, color=TEAL), [e.animate.set_fill(TEAL, 1), *[p.animate.set_fill(BLUE_ if k in (0, 3) else CORAL, .35) for k, p in enumerate(plaq)]])
        dd = T(r"distance $d$: the code survives any $\lfloor (d-1)/2 \rfloor$ errors; bigger $d$, more photons", 28, MUTED).move_to(DOWN*3.3)
        self.beat("The distance d is the smallest number of errors that can fool the code. Distance three corrects any single error; | larger codes correct more, but need more photons, and more photons mean more chances to fail.",
                  None, FadeIn(dd))

        # ---------------- 2
        self.sec("The threshold")
        ax = Axes(x_range=[1, 4.1, 1], y_range=[0, .5, .1], x_length=7.4, y_length=4.4, tips=False, axis_config=dict(color=MUTED, stroke_width=2)).move_to(LEFT*1.7+DOWN*.4)
        xl = VGroup(*[T(r"%d\%%" % v, 22, MUTED).next_to(ax.c2p(v, 0), DOWN, .15) for v in (1, 2, 3, 4)])
        yl = VGroup(*[T("%.1f" % v, 22, MUTED).next_to(ax.c2p(1, v), LEFT, .15) for v in (0, .2, .4)])
        xt = T(r"photon loss", 24, MUTED).next_to(ax, DOWN, .55); yt = T(r"block failure, v1 links", 24, MUTED).next_to(ax, UP, .2).align_to(ax, LEFT)
        L = [1, 2, 2.5, 3, 3.5, 4]
        d3 = lineplot(ax, L, [.0097, .0573, .0937, .1447, .2033, .2580], BLUE_)
        d5 = lineplot(ax, L, [.0017, .0397, .0897, .1797, .2940, .3867], TEAL)
        d7 = lineplot(ax, L, [.0, .0183, .0777, .2150, .3810, .4523], GOLD)
        leg = col(T(r"$d=3$", 26, BLUE_), T(r"$d=5$", 26, TEAL), T(r"$d=7$", 26, GOLD), buff=.2).move_to(RIGHT*4.8+UP*1.6)
        thr = DashedLine(ax.c2p(2.6, 0), ax.c2p(2.6, .5), color=CORAL)
        tl = T(r"threshold between 2\% and 3\%", 26, CORAL).move_to(RIGHT*4.6+DOWN*.6)
        self.beat("Whether bigger codes help is decided by one number, the threshold. | Here is the first generation PRAMATRA link model, with only photon loss switched on. "
                  "On the horizontal axis, loss per photon; up, the chance that a block of d rounds fails. | Distance three. | Distance five. | Distance seven. "
                  "| At two percent loss the curves are in the right order: three, five, seven give six, four, and two percent failure. Bigger is better. "
                  "| At three percent they have crossed: fourteen, eighteen and twenty one percent. Bigger is worse. The threshold lies in between.",
                  None, [Create(ax), FadeIn(xl), FadeIn(yl), FadeIn(xt), FadeIn(yt)], [Create(d3), FadeIn(leg[0])], [Create(d5), FadeIn(leg[1])], [Create(d7), FadeIn(leg[2])],
                  Indicate(VGroup(d3[2], d5[2], d7[2]), color=TEAL), [Create(thr), FadeIn(tl)])
        self.beat("Below threshold, adding qubits suppresses errors exponentially. Above it, adding qubits only adds failures. Everything in fault tolerance is about getting the hardware below this line, with margin. Margin matters because the threshold is not one number: it moves with the link design, the detector, the decoder and the noise model, as the next sections show. A machine that sits just under one threshold estimate may sit above the next.",
                  None)

        # ---------------- 3
        self.sec("Sign errors and flags")
        se = VGroup(card("v1, 1\\% loss, sign error 5e-4 per merge", r"$d$ = 3, 5, 7 fail 0.108, 0.160, 0.197: bigger already worse", w=5.6, color=CORAL, hs=26, bs=25),
                    card("v2 emitters + boosted, merge 2.5e-3", r"0.041, 0.048, 0.030: not yet resolved, but no longer collapsing", w=5.6, color=TEAL, hs=26, bs=25)).arrange(RIGHT, buff=.45, aligned_edge=UP).move_to(UP*1.3)
        why = T(r"a linear-optical link needs 5 to 13 imperfect two-photon merges; each can flip a sign", 28, MUTED, w=12).move_to(DOWN*.6)
        self.beat("Loss is not the only enemy. Each fusion link is built from several two photon interference steps, called merges, and an imperfect merge can flip a sign. "
                  "| With the first generation links, a sign error of only five parts in ten thousand per merge already makes bigger codes worse, even at one percent loss. "
                  "| With deterministic emitters, one merge per link, and boosted fusion, the same codes tolerate five times larger merge errors before the order breaks. | "
                  "The reason is simple counting: a linear optical link needs between five and thirteen merges, and every one is a chance to flip a sign.",
                  None, FadeIn(se[0]), FadeIn(se[1]), FadeIn(why))
        fl = VGroup(*[bars([a, b], ["no flag", "flag 0.95"], w=2.8, h=1.7, color=c, fs=20, fmt="%.3f", vmax=.5) for (a, b), c in [((.493, .133), CORAL), ((.035, .001), TEAL)]]).arrange(RIGHT, buff=1.6).move_to(DOWN*2.4)
        ft = VGroup(T("v1", 24, CORAL).next_to(fl[0], LEFT, .3), T("v2", 24, TEAL).next_to(fl[1], LEFT, .3))
        self.beat("A second weapon is flagging: when a link knows that it probably failed, it tells the decoder, which treats it as an erasure instead of a hidden error. "
                  "| For distance seven at merge error two and a half thousandths, flagging ninety five percent of faults takes the first design from forty nine to thirteen percent failure, "
                  "| and the second design from three and a half percent to one in a thousand.",
                  [FadeOut(why)], [FadeIn(fl[0]), FadeIn(ft[0])], [FadeIn(fl[1]), FadeIn(ft[1])])

        # ---------------- 4
        self.sec("Which code?")
        rows = {r["code"]+" "+r["n"]: r for r in csv.DictReader(open(os.path.join(DATA, "p12_loss.csv")))}
        X = [.002, .003, .004, .005, .006, .008, .01]
        ax2 = Axes(x_range=[.002, .0101, .002], y_range=[0, 1, .25], x_length=7.0, y_length=4.2, tips=False, axis_config=dict(color=MUTED, stroke_width=2)).move_to(LEFT*2.0+DOWN*.3)
        xl2 = VGroup(*[T(r"%.1f\%%" % (100*v), 22, MUTED).next_to(ax2.c2p(v, 0), DOWN, .15) for v in (.002, .004, .006, .008, .01)])
        yl2 = VGroup(*[T("%.1f" % v, 22, MUTED).next_to(ax2.c2p(.002, v), LEFT, .15) for v in (0, .5, 1)])
        xt2 = T(r"photon loss", 24, MUTED).next_to(ax2, DOWN, .55); yt2 = T(r"logical failure per round", 24, MUTED).next_to(ax2, UP, .2).align_to(ax2, LEFT)
        sel = [("surface d=5 25", BLUE_, r"surface $d=5$"), ("surface d=13 169", TEAL, r"surface $d=13$"), ("bicycle 144", GOLD, r"bicycle [[144,12,12]]"), ("PG(28) 74", CORAL, r"PG(2,8) [[74,18,10]]")]
        cur = [lineplot(ax2, X, [float(rows[k][str(x)]) for x in ("0.002", "0.003", "0.004", "0.005", "0.006", "0.008", "0.01")], c, .05) for k, c, _ in sel]
        lg2 = col(*[T(n, 24, c) for _, c, n in sel], buff=.2).move_to(RIGHT*4.7+UP*1.4)
        self.beat("Not all codes are equal. Here are four families under the same photon loss model. | The surface code at distance five, | the surface code at distance thirteen, "
                  "| a bivariate bicycle code that stores twelve logical qubits in one hundred forty four, | and a projective plane code from part fourteen. "
                  "| The best of them fall off a cliff between six and eight tenths of a percent loss per photon, and the projective plane code already fails at three tenths. That cliff is far below what the chip achieves today.",
                  [Create(ax2), FadeIn(xl2), FadeIn(yl2), FadeIn(xt2), FadeIn(yt2)], [Create(cur[0]), FadeIn(lg2[0])], [Create(cur[1]), FadeIn(lg2[1])],
                  [Create(cur[2]), FadeIn(lg2[2])], [Create(cur[3]), FadeIn(lg2[3])], None)
        self.wipe()
        ph = bars([13974, 6542, 1894, 1380, 690], [r"surface 13", r"surface 9", r"surface 5", r"[[144,12,12]]", r"[[72,12,6]]"], w=9, h=3.6, color=TEAL, fs=22, fmt="%d").move_to(DOWN*.4)
        pc = T(r"photons per logical qubit per round", 28, MUTED).next_to(ph, UP, .45)
        self.beat("The reason to care about the bicycle codes is cost. | Count photons per logical qubit per round. The distance thirteen surface code needs almost fourteen thousand. "
                  "| The gross code, one hundred forty four twelve twelve, reaches a similar distance with about fourteen hundred, ten times fewer. "
                  "| The catch is that its checks are long range, which a flat grid cannot wire. That is why the optical switches of part thirteen matter.",
                  FadeIn(pc), LaggedStart(*[FadeIn(b, shift=UP*.2) for b in ph[:3]], lag_ratio=.2), LaggedStart(*[FadeIn(b, shift=UP*.2) for b in ph[3:]], lag_ratio=.2), None)

        # ---------------- 5
        self.sec("Circuit-level noise")
        P = [.001, .002, .004, .006, .008, .010]
        ax3 = Axes(x_range=[.001, .0105, .003], y_range=[0, .1, .025], x_length=7.0, y_length=4.2, tips=False, axis_config=dict(color=MUTED, stroke_width=2)).move_to(LEFT*2.0+DOWN*.3)
        xl3 = VGroup(*[T(r"%.1f\%%" % (100*v), 22, MUTED).next_to(ax3.c2p(v, 0), DOWN, .15) for v in (.001, .004, .007, .01)])
        yl3 = VGroup(*[T("%.2f" % v, 22, MUTED).next_to(ax3.c2p(.001, v), LEFT, .15) for v in (0, .05, .1)])
        xt3 = T(r"two-qubit gate error $p_{2q}$", 24, MUTED).next_to(ax3, DOWN, .55); yt3 = T(r"logical failure", 24, MUTED).next_to(ax3, UP, .2).align_to(ax3, LEFT)
        c5 = lineplot(ax3, P, [0, .0025, .005, .01, .0475, .065], BLUE_, .05)
        c7 = lineplot(ax3, P, [0, 0, .0025, .01, .0275, .0575], TEAL, .05)
        c11 = lineplot(ax3, P, [0, 0, 0, .005, .0175, .0725], GOLD, .05)
        lg3 = col(T(r"surface $d=5$", 24, BLUE_), T(r"$d=7$", 24, TEAL), T(r"$d=11$ (16 chips)", 24, GOLD), buff=.2).move_to(RIGHT*4.6+UP*1.4)
        nt3 = T(r"at $p_{2q}=1\%$: 0.065, 0.058, 0.073, no gain from $d$", 24, CORAL, w=4.2).move_to(RIGHT*4.6+DOWN*1.0)
        self.beat("The loss studies treat each photon separately. A harsher test simulates the code gate by gate, with hook errors, and with the seams between four by four chiplets. "
                  "| Here the surface code at distance five, | seven, | and eleven, which spans sixteen chips. | At six tenths of a percent gate error, distance eleven still helps: half the failure of five and seven. "
                  "| At one percent there is no gain at all: the curves have met, and distance eleven is the worst. So the circuit level threshold for this layout is somewhere below one percent.",
                  [Create(ax3), FadeIn(xl3), FadeIn(yl3), FadeIn(xt3), FadeIn(yt3)], [Create(c5), FadeIn(lg3[0])], [Create(c7), FadeIn(lg3[1])], [Create(c11), FadeIn(lg3[2])],
                  None, FadeIn(nt3))
        self.wipe()
        bc = VGroup(card("BCH family", r"codes built over $\mathrm{GF}(2^m)$, $m = 3..7$, for the scale-out catalogue; distances are randomized upper bounds", w=5.6, color=VIO, hs=26, bs=24),
                    card("Steane on one chip", r"[[7,1,3]] on 13 lanes: fails 0.013 at merge error 1e-4, 0.052 at visibility 0.995", w=5.6, color=TEAL, hs=26, bs=24)).arrange(RIGHT, buff=.45, aligned_edge=UP).move_to(UP*.3)
        self.beat("Two smaller pieces complete the catalogue. | A family of BCH based codes over Galois fields of size eight to one hundred twenty eight, whose distances are, honestly, only randomized upper bounds. "
                  "| And the Steane code, which fits on a single four by four chip using thirteen lanes. It fails about one percent of the time at very clean merges, and five percent at today's visibility. "
                  "This is the one you can watch recover live in the studio.", None, FadeIn(bc[0]), FadeIn(bc[1]))

        # ---------------- 6
        self.sec("The decoder must keep up")
        t1 = box(col(T(r"\textbf{Tier 1}", 28, TEAL), T(r"BP + peeling", 26), T(r"4.0 to 4.8 ns", 26, GOLD), buff=.2, edge=ORIGIN), TEAL).move_to(LEFT*4.4+UP*1.1)
        t2 = box(col(T(r"\textbf{Tier 2}", 28, VIO), T(r"OSD-2", 26), T(r"653 to 20410 ns", 26, GOLD), buff=.2, edge=ORIGIN), VIO).move_to(RIGHT*0.0+UP*1.1)
        ar = Arrow(t1.get_right(), t2.get_left(), color=MUTED, buff=.1); al = T("hard cases", 22, MUTED).next_to(ar, UP, .1)
        asic = card("Modelled 7 nm ASIC", r"0.54 to 2.63 mm$^2$, 6.5 to 105.7 mW. An analytical model: no RTL, no synthesis.", w=3.6, color=CORAL, hs=26, bs=23).move_to(RIGHT*4.7+UP*1.1)
        self.beat("Syndromes arrive every round, and the decoder must answer before the next feed-forward needs the frame. | The design uses two tiers. "
                  "A fast first tier, belief propagation plus peeling, answers in four to five nanoseconds for the easy cases. | "
                  "Hard cases go to ordered statistics decoding, which takes from under a microsecond to twenty microseconds. "
                  "| Placed on a seven nanometre chip, the model says half a square millimetre to two and a half, and from seven to one hundred milliwatts. "
                  "But be clear, that is an analytical estimate. No circuit has been written or synthesised.",
                  None, FadeIn(t1), [Create(ar), FadeIn(al), FadeIn(t2)], FadeIn(asic))
        cpu = bars([1577.6, 15.78, 1.0], ["CPU only", r"100$\times$ FPGA", "keeps up"], w=6, h=2.2, color=CORAL, fs=22, fmt="%.1f", vmax=1577.6).move_to(DOWN*2.2)
        cc = T(r"backlog ratio $\rho$, surface $d=11$", 24, MUTED).next_to(cpu, LEFT, .5)
        self.beat("Why not just use a computer? | Because a CPU falls behind: for distance eleven, decoding on a CPU is about sixteen hundred times too slow for the syndrome rate. "
                  "| Even a hundred FPGAs leave a factor of sixteen, and the simulation's verdict is blunt: it needs a parallel pipeline. A decoder that falls behind makes every logical gate wait, forever.",
                  None, [FadeIn(cc), FadeIn(cpu[0])], FadeIn(cpu[1:]))

        # ---------------- 7
        self.sec("Where PRAMATRA stands")
        gap = VGroup(*[VGroup(T(a, 26, w=3.6), box(T(b, 24, TEAL), TEAL, buff=.14), box(T(c, 24, CORAL), CORAL, buff=.14)).arrange(RIGHT, buff=.6) for a, b, c in [
            ("loss per photon", r"code cliff $\approx$0.6\%", r"best design 6.55\%"),
            ("sign error per merge", r"$\lesssim$3e-4 (linear optics)", r"25$\times$ over (audit)"),
            ("gate error, grid layout", r"$<$1\%", r"model: 0.25\% at V=0.995")]]).arrange(DOWN, buff=.55).move_to(DOWN*.2)
        hd = VGroup(T(r"\textbf{needed}", 24, TEAL).move_to([gap[0][1].get_x(), 2.4, 0]), T(r"\textbf{now}", 24, CORAL).move_to([gap[0][2].get_x(), 2.4, 0]))
        self.beat("So where does the chip stand? Three gaps. | Loss per photon: the codes need well below one percent; the best design loses six and a half. "
                  "| Sign errors: the linear optical GHZ assembly is, by the project's own audit, twenty five times over threshold. "
                  "| Gate error at the circuit level looks fine on paper: a quarter of a percent in the model, below the one percent crossing. But that is a model, not a device. "
                  "| Error correction is ready in software. The hardware it needs does not exist yet.",
                  FadeIn(hd), FadeIn(gap[0]), FadeIn(gap[1]), FadeIn(gap[2]), Indicate(VGroup(*[g[2] for g in gap]), color=CORAL))
        cl = T(r"what closes it: lower-loss parts, deterministic emitters, true PNR detectors, flagged erasures", 26, GOLD, w=12).move_to(DOWN*3.0)
        self.beat("What would close these gaps? | Lower loss in every component, so that each photon loses well under one percent. Deterministic emitters, so each link needs one merge instead of five to thirteen. "
                  "True photon number resolving detectors, so boosted fusion really reaches seventy five percent. And flags, so that most failures arrive as known erasures rather than hidden errors. "
                  "None of these is exotic, but every one of them is a hardware result that has to be measured, not simulated.", None, FadeIn(cl))

        self.closing("Let me sum up part twelve.| Parity checks reveal errors without revealing the data, and a decoder turns the syndrome into a free Pauli frame correction.| "
                     "Below threshold bigger codes win; for the first generation links the loss threshold lies between two and three percent, and sign errors break it much sooner.| "
                     "Bicycle codes need ten times fewer photons than the surface code, but need long range links.| "
                     "The decoder is a two tier analytical design that must be parallel, and the best design's loss is still six and a half times the one percent target.",
                     r"Checks measure parity, not data; corrections go into the Pauli frame",
                     r"v1 loss threshold between 2\% and 3\%; sign errors break it far sooner",
                     r"Bicycle [[144,12,12]]: 1380 photons per logical round vs 13974",
                     r"Decoder must be parallel; loss is 6.5$\times$ the 1\% target")
