from common import *

def proof():
    """visibility -> (Mermin, CHSH) from R/pramatra/proof.txt"""
    out = []
    for l in open(os.path.join(DATA, "p03_proof.txt")):
        m = re.match(r"visibility ([\d.]+): Mermin (-?[\d.]+) .*CHSH (-?[\d.]+)", l)
        if m: out.append(tuple(abs(float(x)) for x in m.groups()))
    return sorted(out)

def plot_axes(xr, yr, w=6, h=3.6, xl="", yl="", xt=None, yt=None, fs=22):
    ax = Axes(x_range=xr, y_range=yr, x_length=w, y_length=h, tips=False, axis_config=dict(color=MUTED, stroke_width=2))
    g = VGroup(ax)
    for v in (xt or []): g.add(T("%g" % v, fs, MUTED).next_to(ax.c2p(v, yr[0]), DOWN, .12))
    for v in (yt or []): g.add(T("%g" % v, fs, MUTED).next_to(ax.c2p(xr[0], v), LEFT, .12))
    if xl: g.add(T(xl, fs+2, MUTED).next_to(ax.x_axis, DOWN, .5))
    if yl: g.add(T(yl, fs+2, MUTED).rotate(PI/2).next_to(ax.y_axis, LEFT, .55))
    return ax, g

class S03(Talk):
    num, title, sub = 3, "Entanglement", "GHZ tiles, fusion links, Mermin, CHSH and PPT"
    def construct(self):
        self.opening("Part three is about entanglement, the resource that a one way quantum computer consumes. We will see how the chip makes small entangled states, how it glues them together, and how we can prove, in simulation, that the result really is entangled.")

        # ---------------------------------------------------------------- 1
        self.sec("Entanglement is the fuel")
        P = {(r, c): np.array([-3+1.2*c, 1.4-1.1*r, 0]) for r in range(3) for c in range(6)}
        E = [((r, c), (r, c+1)) for r in range(3) for c in range(5)] + [((r, c), (r+1, c)) for r in range(2) for c in range(6)]
        cl = Net(P, E, r=.2, edge=TEAL, ew=3, label=False)
        t = T("a cluster state: every line is entanglement", 30).move_to(UP*2.7)
        self.beat("In a one way machine, the computation is carved out of a large entangled state, called a cluster state. | Each circle is a photon and each line is entanglement between neighbours. | Measuring the photons, column by column, moves the information along and applies the gates. But nobody can make such a big state in one go with photons; it is built from small pieces.",
                  t, RT(2.5, Create(cl)), RT(3, LaggedStart(*[a for c in range(4) for r in range(3) for a in cl.fill((r, c), GOLD)], lag_ratio=.05)))
        self.wipe()
        pieces = VGroup()
        for i in range(4):
            Q = {j: np.array([-4.5+3*i+.8*math.cos(2*PI*j/3+PI/2), .3+.8*math.sin(2*PI*j/3+PI/2), 0]) for j in range(3)}
            pieces.add(Net(Q, [(0, 1), (1, 2), (0, 2)], r=.2, edge=GOLD, ew=3, label=False))
        g3 = T(r"GHZ-3: $\frac{1}{\sqrt2}(|000\rangle + |111\rangle)$", 34).move_to(UP*2.4)
        fl = T("fusion links glue the pieces, one heralded attempt at a time", 30, MUTED).move_to(DOWN*2.4)
        links = VGroup(*[DashedLine(pieces[i].at(2), pieces[i+1].at(1), color=CORAL, stroke_width=4) for i in range(3)])
        self.beat("The small pieces are three photon GHZ states, | in which all three photons are either zero or all are one, at once. | These pieces are then glued together by fusion links, | each of which is a probabilistic, heralded measurement on one photon from each piece.",
                  None, RT(2, FadeIn(g3), LaggedStart(*[Create(p) for p in pieces], lag_ratio=.3)), fl, Create(links))

        # ---------------------------------------------------------------- 2
        self.sec("The GHZ tile in FDTD")
        im = fieldmap("field_ghz.bin", h=2.2)
        im.stretch_to_fit_width(12.6).stretch_to_fit_height(2.6).move_to(UP*1.2)
        cap = T(r"FDTD $|H_z|$ of the GHZ tile at 1.310 $\mu$m (R/pramatra/field\_ghz.bin)", 24, MUTED).next_to(im, DOWN, .2)
        self.beat("Here is the GHZ tile as the FDTD solver sees it. | This is the magnitude of the magnetic field, computed with the compact fourth order scheme, as six photons travel through the couplers of the tile from left to right.",
                  FadeIn(im), cap)
        pr = bars([.031469, .03125], ["tile, FDTD", r"ideal $1/32$"], w=3.4, h=1.7, color=GOLD, fmt="%.5f", fs=22).move_to(LEFT*3.8+DOWN*2.4)
        prl = T("announcement probability", 24).next_to(pr, UP, .2)
        fi = bars([.99907, .99999, .99929], [r"1.308", r"1.310", r"1.312 $\mu$m"], w=4.2, h=1.7, color=TEAL, fmt="%.5f", fs=22, vmax=1).move_to(RIGHT*3.6+DOWN*2.4)
        fil = T("fidelity of the announced state", 24).next_to(fi, UP, .2)
        self.beat("A linear optical GHZ tile only works sometimes. A pattern of detector clicks announces success. | The ideal announcement probability is one in thirty two. The simulated tile gives zero point zero three one four seven, slightly above the ideal, because the real couplers are not exactly fifty fifty. | When it announces, the fidelity of the state is zero point nine nine nine nine nine at the design wavelength, and still above zero point nine nine nine two nanometres either side.",
                  [FadeOut(cap), im.animate.shift(UP*.2)], [FadeIn(prl), FadeIn(pr)], [FadeIn(fil), FadeIn(fi)])

        # ---------------------------------------------------------------- 3
        self.sec("Fusion links: 50\\% and 75\\%")
        lt = card("link tile (type-II fusion)", r"success 0.50073 (ideal 0.5); gate fidelity on success 0.99999 at 1.310 $\mu$m", w=5.6, color=GOLD).move_to(LEFT*3.3+UP*1.6)
        gr = card("Grice boosted fusion", r"$p = 0.750000$, from 218 exact Fock patterns, with $2^k$ ancilla photons per link", w=5.6, color=TEAL).move_to(RIGHT*3.3+UP*1.6)
        self.beat("The fusion link is the two qubit gate of the machine. | A plain linear optical fusion succeeds with probability one half. The simulated tile gives zero point five zero zero seven three, with a gate fidelity of zero point nine nine nine nine nine when it succeeds. | Adding extra ancilla photons, following Grice, raises the success to exactly three quarters. The simulation enumerates two hundred and eighteen photon number patterns to get there.",
                  None, lt, gr)
        # success pie: 50 vs 75
        def pie(p, c, x):
            return VGroup(Circle(1, color=MUTED, stroke_width=2), Sector(radius=1, angle=2*PI*p, start_angle=PI/2, fill_color=c, fill_opacity=.85, stroke_width=0)).move_to([x, -1.6, 0])
        p1, p2, p3 = pie(.5, GOLD, -4.2), pie(.75, TEAL, 0), pie(.28, CORAL, 4.2)
        l1 = T(r"50\%", 30).next_to(p1, DOWN, .2); l2 = T(r"75\% with PNR", 30).next_to(p2, DOWN, .2); l3 = T(r"$<28\%$ with click detectors", 30, CORAL).next_to(p3, DOWN, .2)
        self.beat("But there is a catch, and the audit ranks it third among the hard truths. | Of the two hundred and eighteen Grice patterns, one hundred and forty eight put two or more photons on the same detector. | A detector that only clicks, without counting photons, cannot tell those patterns apart. With click only detectors the boosted success falls from seventy five percent to below twenty eight percent, worse than the plain link.",
                  [FadeIn(p1), FadeIn(l1)], [FadeIn(p2), FadeIn(l2)], [FadeIn(p3), FadeIn(l3)])
        nb = T(r"so Grice 75\% needs photon-number-resolving (PNR) detectors", 30, GOLD).move_to(DOWN*3.5)
        self.beat("So the seventy five percent figure is only available with photon number resolving detectors. Keep this in mind; it returns in the parts list and in the limits.",
                  nb)
        self.wipe()
        u8 = M(r"U_8 = \left(H_4^{\rm even} \oplus H_4^{\rm odd}\right) P_8", size=48).move_to(UP*1.6)
        u8l = T("two 4-mode Hadamards after a fixed shuffle of the 8 modes", 28, MUTED).next_to(u8, DOWN, .35)
        ph1 = card("Phase-1A prototype", r"4 silicon SPADs: click detectors, so the plain 50\% link", w=5.4, color=CORAL, bs=26).move_to(LEFT*3.2+DOWN*1.8)
        ph2 = card("Phase-1B", r"adds pseudo-PNR splitters and more detectors", w=5.4, color=TEAL, bs=26).move_to(RIGHT*3.2+DOWN*1.8)
        self.beat("Inside the boosted tile, the eight optical modes are first shuffled by a fixed permutation, and then two four mode Hadamard networks act, one on the even modes and one on the odd modes. | The first prototype in the parts list has four silicon single photon detectors, which only click, so it is limited to the plain fifty percent link. | The second phase adds pseudo photon number resolution, made by splitting light over several detectors.",
                  [Write(u8), FadeIn(u8l)], ph1, ph2)

        # ---------------------------------------------------------------- 4
        self.sec("Proving it: Mermin and CHSH")
        mer = M(r"\langle XXX\rangle - \langle XYY\rangle - \langle YXY\rangle - \langle YYX\rangle", size=40).move_to(UP*2.3)
        mb = T(r"local realism: at most 2 \quad GHZ: up to 4", 30, MUTED).next_to(mer, DOWN, .3)
        self.beat("How do we know a state is entangled? We test it against local realism. | For three photons, the Mermin combination of correlations is at most two for any classical, local model, | while a perfect GHZ state reaches four.",
                  None, Write(mer), mb)
        d = proof()
        ax, axg = plot_axes([0, 1, .25], [0, 4.2, 1], w=7.4, h=3.6, xl=r"visibility $V$", yl="Bell value", xt=[0, .5, 1], yt=[0, 2, 4])
        axg.move_to(LEFT*1.9+DOWN*1.7)
        mc = VMobject(color=GOLD, stroke_width=3).set_points_as_corners([ax.c2p(v, m) for v, m, c in d])
        cc = VMobject(color=TEAL, stroke_width=3).set_points_as_corners([ax.c2p(v, c) for v, m, c in d])
        b2 = DashedLine(ax.c2p(0, 2), ax.c2p(1, 2), color=CORAL); b28 = DashedLine(ax.c2p(0, 2.828), ax.c2p(1, 2.828), color=VIO)
        leg = col(T(r"Mermin", 28, GOLD), T(r"CHSH", 28, TEAL), T(r"bound 2", 26, CORAL), T(r"bound 2.828", 26, VIO), buff=.25).move_to(RIGHT*4.6+DOWN*1.3)
        self.beat("Here are both tests, computed for the simulated tiles, as a function of the visibility V. | In gold the Mermin value, in teal the two photon CHSH value. The red dashed line is the classical bound of two, and the violet line is the stronger bound of two point eight two eight. | At perfect visibility, Mermin reaches four and CHSH reaches two root two, the quantum maximum. At V equal to zero point nine nine five, Mermin is three point nine five five.",
                  [FadeOut(mb), mer.animate.scale(.75).move_to(UP*2.6), FadeIn(axg)], [Create(mc), Create(cc), Create(b2), Create(b28), FadeIn(leg)], [Flash(ax.c2p(1, 4), color=GOLD), Flash(ax.c2p(.995, 3.9551), color=GOLD)])
        fail = Dot(ax.c2p(.8, 1.8215), radius=.1, color=CORAL)
        fl = T(r"$V = 0.8$: CHSH 1.82 $<$ 2", 26, CORAL).move_to(ax.c2p(.3, 3.5))
        self.beat("As the photons become more distinguishable the violation shrinks. | At a visibility of zero point eight, CHSH drops to one point eight two, below the classical bound. The entanglement can no longer be demonstrated.",
                  None, [GrowFromCenter(fail), FadeIn(fl)])
        self.wipe()
        st = card("how many photons would a real test need?", r"5$\sigma$ above $2\sqrt2$ at $V=0.995$: 382 six-photon inputs (six detectors at 93.4\%); CHSH: 80 announced states per setting, 15261 inputs", w=11, color=BLUE_).move_to(UP*1.2)
        lo = card("honest caveat", r"only announced events are used, so the \emph{detection loophole stays open}", w=11, color=CORAL).move_to(DOWN*1.5)
        self.beat("How long would a real experiment take to show this? | For five standard deviations above two root two at visibility zero point nine nine five, the model needs three hundred and eighty two six photon inputs, with detectors of ninety three point four percent efficiency. CHSH needs about fifteen thousand inputs. | And because only announced events are counted, the detection loophole stays open. This would be a demonstration of entanglement, not a loophole free Bell test.",
                  None, st, lo)
        one = card("one field solution, GHZ and read tiles together", r"Mermin 3.9998; the largest spurious $|\langle XXX\rangle|$ is 0.0163", w=11, color=GOLD).move_to(DOWN*3.1)
        self.beat("One more check closes the loop. When the GHZ tile and the read tile are simulated together in a single field solution, the Mermin value is still three point nine nine nine eight.",
                  [st.animate.shift(UP*.6), lo.animate.shift(UP*.6), one])

        # ---------------------------------------------------------------- 4b
        self.sec("Measuring in the right basis: the read tile")
        rd = bars([.0101, .00227], [r"v1, linearised index", "after the fix"], w=5, h=2.6, color=CORAL, fmt="%.4f rad", fs=24).move_to(LEFT*3+DOWN*.7)
        rdl = T(r"worst read-tile phase error (at $-3\pi/4$)", 30).move_to(UP*2.4)
        rds = col(T(r"Mermin needs $X$ and $Y$ measurements:", 28), T("the read tile sets that angle", 28), T("a phase error tilts the basis", 28), T("and lowers every correlation", 28, CORAL), buff=.3).move_to(RIGHT*3.4+DOWN*.3)
        self.beat("These tests need one more ingredient: measuring each photon in the X or Y basis. That is the job of the read tile, an interferometer whose phase sets the measurement angle. | Any error in that phase tilts the basis and lowers every measured correlation. | In version one, a linearised model of the index change gave a worst case phase error of zero point zero one radians, at minus three pi over four. | After the fix it is zero point zero zero two three radians, more than four times smaller.",
                  rdl, FadeIn(rds), FadeIn(rd[0]), FadeIn(rd[1]))

        # ---------------------------------------------------------------- 5
        self.sec("Entanglement of the source: PPT")
        rho = M(r"\rho^{T_B}\ \text{has a negative part} \iff \text{entangled (Gaussian, two modes)}", size=36).move_to(UP*2.3)
        bp = bars([.7739, .7965, .8869, .4310, .4879, .7155], ["0\%", "10\%", "50\%", "0\%", "10\%", "50\%"], w=9, h=2.6, color=VIO, fmt="%.4f", fs=22, vmax=1.15).move_to(DOWN*.6)
        for b in bp[3:]: b[0].set_fill(TEAL)
        g1 = T("pump 0.003", 26, VIO).next_to(bp[1], DOWN, .75); g2 = T("pump 0.010", 26, TEAL).next_to(bp[4], DOWN, .75)
        th = DashedLine(bp.get_corner(DL)+[-.2, 0, 0], bp.get_corner(DL)+[9.4, 0, 0], color=MUTED).move_to(bp[0][0].get_bottom()+UP*2.6/1.15); th.set_x(bp.get_center()[0])
        thl = T("1: separable boundary", 24, CORAL).next_to(th, UP, .1).align_to(th, RIGHT)
        self.beat("The pair source has its own entanglement test, the positive partial transpose criterion. | For the two mode squeezed state it reduces to one number, the smallest symplectic eigenvalue of the partial transpose. Below one means entangled. | At the weak pump it is zero point seven seven, and at the stronger pump zero point four three: stronger squeezing, more entanglement. | Loss pushes both towards one, but even after losing half of the light they stay below it. | The number is also converged: at the stronger pump, fourteen, twenty and twenty eight grid points per wavelength give zero point four three one, zero point four two eight and zero point four two seven.",
                  None, Write(rho), [FadeIn(bp), FadeIn(g1), FadeIn(g2)], [Create(th), FadeIn(thl)], Indicate(VGroup(*bp[3:]), color=TEAL))

        # ---------------------------------------------------------------- 6
        self.sec("Distinguishability is the enemy")
        vv = bars([4.0, 3.9551, 3.5649, 3.1591, 2.4328], ["1.000", "0.995", "0.950", "0.900", "0.800"], w=8, h=3, color=GOLD, fmt="%.3f", fs=24).move_to(LEFT*1+DOWN*.6)
        vl = T(r"Mermin value against visibility $V$", 28).move_to(UP*2.4)
        bd = DashedLine(vv.get_left()+RIGHT*0, vv.get_right(), color=CORAL).move_to(vv[0][0].get_bottom()+UP*3*2/4+RIGHT*3*0)
        bd.set_x(vv.get_center()[0])
        side_ = col(T(r"each 1\% of $V$ costs", 26), T(r"about 0.09 of Mermin", 26), T(r"red: local bound 2", 24, CORAL), buff=.25).move_to(RIGHT*5.2+UP*.2)
        self.beat("Here is the main lesson so far. | Every percent of visibility lost costs almost a tenth of the Mermin value, | and the same visibility appears again in error correction, where sign errors from imperfect two photon merges are among the hardest problems. | Making photons truly identical, from independent sources, is the central experimental challenge of the whole design.",
                  vl, RT(2.5, LaggedStart(*[FadeIn(b) for b in vv], lag_ratio=.3)), [Create(bd), FadeIn(side_)], Indicate(vv[4], color=CORAL))

        # ---------------------------------------------------------------- 7
        self.sec("Guarded leaves: entanglement against loss")
        Q = {0: np.array([0, 1.6, 0]), 1: np.array([-1.2, .2, 0]), 2: np.array([0, .2, 0]), 3: np.array([1.2, .2, 0])}
        lf = Net(Q, [(0, 1), (0, 2), (0, 3)], r=.24, edge=GOLD, ew=4, label=False).move_to(LEFT*3.6+UP*.4)
        ll = T("a GHZ-3 leaf hangs off each node", 28).next_to(lf, DOWN, .4)
        self.beat("Fusion has a second weakness besides its success rate: a photon may simply be lost. | The PRAMATRA answer is the guarded leaf. Instead of fusing a bare photon, each node carries a small GHZ three leaf, | so that if one attempt fails or loses a photon, another leaf photon can try again without destroying the node.",
                  None, Create(lf), FadeIn(ll))
        cost = VGroup(card("direct link", "5 photons, 12 cycles; one lost photon kills the run", w=5.4, color=CORAL, bs=26),
                      card(r"guarded 50\% link ($k=6$, $m=3$)", "38 photons, 24 cycles at 41.7 MHz", w=5.4, color=GOLD, bs=26),
                      card(r"Grice-boosted link ($k=5$, $m=3$)", "40 photons, 20 cycles", w=5.4, color=TEAL, bs=26)).arrange(DOWN, buff=.3).move_to(RIGHT*3.4+DOWN*.2)
        self.beat("The protection is paid for in photons. | A direct link costs only five photons and twelve cycles, but a single lost photon ends the whole run. | A guarded fifty percent link costs thirty eight photons and twenty four cycles. | A Grice boosted guarded link costs forty photons and twenty cycles: a few more photons, but fewer cycles, because each attempt succeeds more often.",
                  None, cost[0], cost[1], cost[2])
        self.wipe()
        sg = card("the hardest truth of entanglement", r"the linear-optical GHZ-3 assembly is about $25\times$ over the sign-error threshold, with 5 to 13 HOM merges per link; it needs merge error $m \lesssim 3$--$6\times10^{-4}$, or deterministic emitters", w=11.5, color=CORAL).move_to(UP*1.2)
        em = card("the way out", r"substrate B: $^{167}$Er$^{3+}$:LiNbO$_3$ spin-photon cavities, deterministic emitters", w=11.5, color=VIO).move_to(DOWN*1.7)
        self.beat("There is one more problem, and the audit ranks it second. | Every imperfect two photon merge can flip a sign in the entangled state. Building a GHZ three state from independent pairs takes five to thirteen such merges per link, | and the audit finds the result about twenty five times over the sign error threshold. It needs a merge error below about three to six parts in ten thousand. | The alternative that the sources name is deterministic emitters, such as the erbium spin photon cavities of substrate B.",
                  None, sg, Indicate(sg[1][1], color=CORAL), em)

        self.closing("To collect part three. | Small GHZ states are made by a heralded tile that, in FDTD, announces with probability one in thirty two and fidelity above zero point nine nine nine. | Fusion links glue them, at fifty percent, or seventy five percent with Grice boosting, but only with photon number resolving detectors. | Mermin and CHSH tests confirm entanglement in simulation, down to a visibility of about zero point nine, with the detection loophole open. | Distinguishability, measured by V, is the enemy.",
                     r"GHZ tile: $p=0.031469$ (ideal $1/32$), $F=0.99999$",
                     r"fusion: 50\%, or 75\% (Grice) only with PNR detectors",
                     r"Mermin 4.0 at $V=1$; CHSH below 2 at $V=0.8$; loophole open",
                     r"visibility $V$ is the quantity to protect")
