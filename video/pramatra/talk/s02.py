from common import *

def photon(c=GOLD, r=.11):
    return VGroup(Dot(radius=r*2.2, color=c, fill_opacity=.25), Dot(radius=r, color=c))

def plot_axes(xr, yr, w=6, h=3.6, xl="", yl="", xt=None, yt=None, fs=22):
    ax = Axes(x_range=xr, y_range=yr, x_length=w, y_length=h, tips=False,
              axis_config=dict(color=MUTED, stroke_width=2, include_numbers=False))
    g = VGroup(ax)
    for v in (xt or []): g.add(T(("%g" % v), fs, MUTED).next_to(ax.c2p(v, yr[0]), DOWN, .12))
    for v in (yt or []): g.add(T(("%g" % v), fs, MUTED).next_to(ax.c2p(xr[0], v), LEFT, .12))
    if xl: g.add(T(xl, fs+2, MUTED).next_to(ax.x_axis, DOWN, .5))
    if yl: g.add(T(yl, fs+2, MUTED).rotate(PI/2).next_to(ax.y_axis, LEFT, .55))
    return ax, g

class S02(Talk):
    num, title, sub = 2, "Light as qubits", "dual rail, couplers, phases, HOM and the pair source"
    def construct(self):
        self.opening("Part two. Before we can build a quantum processor out of light, we need to say what a qubit of light is, how we rotate it, how two photons interact, and where the photons come from.")

        # ---------------------------------------------------------------- 1
        self.sec("Dual-rail encoding")
        wg = waveguides(2, L=9, sep=1.4).move_to(UP*.6)
        l0 = M(r"|0\rangle", size=44).next_to(wg[1], LEFT, .3); l1 = M(r"|1\rangle", size=44).next_to(wg[0], LEFT, .3)
        p = photon().move_to(wg[1].get_start())
        self.beat("A qubit of light is one photon shared between two waveguides. | If the photon travels in the upper guide we call it zero, | and if it travels in the lower guide we call it one. This is dual rail encoding.",
                  Create(wg), [FadeIn(l0), FadeIn(p)], [FadeIn(l1), p.animate.move_to(wg[1].get_center())])
        pa, pb = photon(GOLD, .09).move_to(wg[1].get_center()), photon(GOLD, .09).move_to(wg[0].get_center())
        sup = M(r"\alpha\,|0\rangle + \beta\,|1\rangle", size=48).move_to(DOWN*1.6)
        why = T("loss is detectable: no click on either rail means the photon is gone", 28, MUTED).move_to(DOWN*2.8)
        self.beat("The interesting states are superpositions, | where the single photon is in both guides at once, with amplitudes alpha and beta. | The encoding has a useful property: if the photon is lost, neither rail clicks, so loss announces itself instead of silently corrupting the answer.",
                  [FadeOut(p), FadeIn(pa), FadeIn(pb)], Write(sup), why)
        self.play(pa.animate.move_to(wg[1].get_end()), pb.animate.move_to(wg[0].get_end()), run_time=1.5)

        # ---------------------------------------------------------------- 2
        self.sec("The directional coupler")
        cpl = VGroup()
        for s in (1, -1):
            pts = [[-5, s*1.0, 0], [-2.2, s*1.0, 0], [-1.2, s*.18, 0], [1.2, s*.18, 0], [2.2, s*1.0, 0], [5, s*1.0, 0]]
            cpl.add(VMobject(color=BLUE_, stroke_width=5).set_points_smoothly([np.array(q) for q in pts]))
        cpl.move_to(UP*1.2)
        lab = T(r"two guides run close; the evanescent field hops across", 28, MUTED).next_to(cpl, DOWN, .35)
        bs = M(r"U_{\rm BS}=\begin{pmatrix}\sqrt{1-\eta} & i\sqrt{\eta}\\ i\sqrt{\eta} & \sqrt{1-\eta}\end{pmatrix}", size=40).move_to(DOWN*1.9)
        self.beat("The basic optical gate is the directional coupler. | Two waveguides are brought close together for a short length, and light leaks from one to the other through its evanescent tail. | Mathematically it is a two by two unitary, a beam splitter, where eta is the fraction of power that crosses over.",
                  Create(cpl), lab, Write(bs))
        ph = photon().move_to(cpl[0].get_start())
        self.play(MoveAlongPath(ph, cpl[0]), run_time=2); self.remove(ph)
        # coupler data from R/pramatra/couplers.json
        runs = json.load(open(os.path.join(DATA, "p02_couplers.json")))["runs"]
        fine = sorted([(r["Lc"], r["cross"][1]) for r in runs if r["h"] == 0.01])
        coarse = sorted([(r["Lc"], r["cross"][1]) for r in runs if r["h"] == 0.032])
        ax, axg = plot_axes([0, 16, 2], [0, 1, .25], w=6.2, h=3.6, xl=r"coupling length $L_c$ ($\mu$m)", yl="cross power", xt=[0, 4, 8, 12, 16], yt=[0, .5, 1])
        axg.move_to(LEFT*3.0+DOWN*.4)
        a1, a2 = math.asin(math.sqrt(fine[1][1])), math.asin(math.sqrt(fine[2][1])); k = (a2-a1)/(fine[2][0]-fine[1][0]); L0 = a1/k-fine[1][0]
        curve = ax.plot(lambda L: math.sin(k*(L+L0))**2, x_range=[0, 16], color=MUTED, stroke_width=2)
        dots = VGroup(*[Dot(ax.c2p(L, c), radius=.09, color=GOLD) for L, c in fine])
        dc = VGroup(*[Square(.16, color=CORAL, stroke_width=2.5).move_to(ax.c2p(L, c)) for L, c in coarse])
        txt = col(T(r"FDTD at 1.31 $\mu$m, 1310 nm SOI", 26, INK),
                  T(r"$\bullet$ fine grid $h = 0.010\,\mu$m", 26, GOLD),
                  T(r"$\square$ coarse grid $h = 0.032\,\mu$m", 26, CORAL),
                  T(r"grey: $\sin^2$ fit, a guide for the eye", 24, MUTED), buff=.3).move_to(RIGHT*3.7+UP*.4)
        self.beat("How much crosses over depends on how long the guides stay close. | Here are FDTD results for a thirteen ten nanometre silicon coupler, at three coupling lengths. | The gold dots are on the finest grid, and the red squares on a coarse grid; the grey curve is a sine squared fit to guide the eye. | At eight microns the coupler splits the light almost exactly in half.",
                  [FadeOut(cpl), FadeOut(lab), FadeOut(bs)], [FadeIn(axg), Create(curve)], [FadeIn(dots), FadeIn(dc), FadeIn(txt)], Indicate(dots[1], scale_factor=2))
        res = card("8 $\mu$m coupler, coarse grid", r"cross 0.443 / 0.496 / 0.552 over three wavelengths; $|S|^2\le 0.9999$, so passive", w=5.4, color=BLUE_, bs=26).move_to(RIGHT*3.7+DOWN*2.35)
        self.beat("The same coupler, checked at three wavelengths, crosses zero point four four, zero point five zero and zero point five five of the power. | And the total transmitted power never exceeds one: the simulated device does not create energy, as a passive device must not.",
                  None, res)
        self.wipe()
        sin = card("810 nm silicon nitride", r"$n_{\rm eff}=1.83370$ in cladding 1.453;\\ $L_{50}=2.982\,\mu$m, $L_{100}=11.687\,\mu$m, $\kappa = 0.09022$ rad/$\mu$m", w=8, color=TEAL)
        self.beat("For the room temperature die at eight hundred and ten nanometres, the guides are silicon nitride with an effective index of one point eight three. | A fifty fifty coupler needs about three microns, and full transfer about eleven point seven microns.",
                  None, sin)

        # ---------------------------------------------------------------- 3
        self.sec("Phases and the Mach-Zehnder interferometer")
        mz = VGroup()
        for s in (1, -1):
            pts = [[-5.5, s*.9, 0], [-4, s*.9, 0], [-3.3, s*.2, 0], [-2.5, s*.2, 0], [-1.8, s*.9, 0], [1.8, s*.9, 0], [2.5, s*.2, 0], [3.3, s*.2, 0], [4, s*.9, 0], [5.5, s*.9, 0]]
            mz.add(VMobject(color=BLUE_, stroke_width=5).set_points_smoothly([np.array(q) for q in pts]))
        htr = Rectangle(width=2.6, height=.28, fill_color=CORAL, fill_opacity=.85, stroke_width=0).move_to([0, .9, 0])
        hl = T(r"TiN heater: phase $\phi$", 26, CORAL).next_to(htr, UP, .2)
        g = VGroup(mz, htr, hl).move_to(UP*1.6)
        self.beat("A coupler alone has a fixed split. To make it programmable, we put two couplers in a row with a phase shifter between them. | The phase shifter is a tiny heater. Warming the glass changes its refractive index, and so the phase phi of the light in that arm. | This is the Mach Zehnder interferometer, and it is the workhorse of every photonic chip.",
                  Create(mz), [FadeIn(htr), FadeIn(hl)], None)
        ax, axg = plot_axes([0, PI, PI/4], [0, 1, .5], w=6.4, h=3.0, xl=r"phase $\phi$ (rad)", yl=r"$T_{\rm cross}$", xt=[0, 1, 2, 3], yt=[0, .5, 1])
        axg.move_to(LEFT*2.7+DOWN*1.75)
        born = ax.plot(lambda f: math.cos(f/2)**2, x_range=[0, PI], color=MUTED, stroke_width=2.5)
        pts = [(0.0, .99945), (.7854, .85288), (1.5708, .49907), (3.1416, 0.0)]
        dd = VGroup(*[Dot(ax.c2p(a, b), radius=.09, color=GOLD) for a, b in pts])
        side_ = col(T(r"grey: $\cos^2(\phi/2)$ (Born)", 26, MUTED), T(r"gold: FDTD at 4 DAC words", 26, GOLD),
                    T(r"max error 0.00093", 26), T(r"0x4000 ($\pi/2$): $T=0.49907$", 26), buff=.28).move_to(RIGHT*4.2+DOWN*1.6)
        self.beat("The ideal interferometer sends a fraction cosine squared of phi over two to the cross port. | The phase is set by a sixteen bit DAC word. FDTD was run at four of those words, | and the simulated transmission sits on the ideal curve to within one part in a thousand. At the word four thousand hex, a phase of pi over two, it splits the light zero point four nine nine to zero point five.",
                  [FadeIn(axg), Create(born)], RT(2, LaggedStart(*[GrowFromCenter(d) for d in dd], lag_ratio=.3)), FadeIn(side_))
        self.wipe()
        hp = bars([13.4, 87.9, 63.3, 39.2], [r"SOI", r"SiN", r"SiN trench", r"SiN 810 tr."], w=8, h=3.2, color=CORAL, fmt="%.1f", fs=24).move_to(DOWN*.4)
        ht = T(r"heater power for a $\pi$ phase shift, $P_\pi$ (mW)", 30).move_to(UP*2.4)
        st = T(r"settles to 99\% in 19.5--46.2 $\mu$s: heaters are for slow configuration, not feed-forward", 26, MUTED).move_to(DOWN*3.2)
        self.beat("Heaters are cheap and simple but not free. | The power for a pi phase shift is thirteen milliwatts in silicon, but almost ninety milliwatts in silicon nitride, | falling to thirty nine milliwatts when air trenches are etched around the eight ten nanometre heater. | They also take twenty to forty six microseconds to settle, so they configure the chip; fast feed forward needs electro optic modulators instead.",
                  ht, RT(1.2, FadeIn(hp[0])), RT(2, LaggedStart(*[FadeIn(b) for b in hp[1:]], lag_ratio=.4)), st)

        tr = bars([19.2, 74.4], ["no trench", "air trench"], w=4, h=2.4, color=TEAL, fmt="$-$%.1f dB", fs=24).move_to(LEFT*3+DOWN*.6)
        trl = T(r"thermal crosstalk to a guide 10 $\mu$m away (SOI)", 28).move_to(UP*2.3)
        trs = col(T("heat spreads sideways", 28), T("and nudges the neighbour's phase;", 28), T("an etched air gap blocks it", 28, TEAL), buff=.3).move_to(RIGHT*3.4+DOWN*.3)
        self.beat("Heat also leaks sideways. A heater warms its neighbour ten microns away and shifts that neighbour's phase, which is a source of calibration error. | Without trenches the crosstalk in silicon is minus nineteen decibels. With an etched air trench it falls to minus seventy four decibels, effectively zero.",
                  [FadeOut(hp), FadeOut(st), FadeOut(ht), FadeIn(trl), FadeIn(trs)], FadeIn(tr))

        # ---------------------------------------------------------------- 3b
        self.sec("A one-qubit gate, step by step")
        sph = VGroup(Circle(1.8, color=MUTED, stroke_width=2), Ellipse(3.6, 1.0, color=MUTED, stroke_width=1.5, stroke_opacity=.6)).move_to(LEFT*3.6+DOWN*.2)
        c0 = sph[0].get_center()
        nl = M(r"|0\rangle", size=34).next_to(sph, UP, .1); sl = M(r"|1\rangle", size=34).next_to(sph, DOWN, .1)
        vec = Arrow(c0, c0+UP*1.8, buff=0, color=GOLD, stroke_width=6)
        self.beat("How does an interferometer become a quantum gate? | Picture the qubit as an arrow on the Bloch sphere: zero at the north pole, one at the south pole. | The phase between the two rails turns the arrow around the vertical axis, and the coupler ratio tilts it toward the equator.",
                  None, [Create(sph), FadeIn(nl), FadeIn(sl)], GrowArrow(vec))
        self.play(Rotate(vec, -PI/3, about_point=c0), run_time=1.2)
        eq = col(M(r"H\cdot Z(\alpha)", size=46), T(r"one step: rotate by $\alpha$, then Hadamard,", 28), T("teleported onto a fresh photon", 28),
                 T(r"any one-qubit unitary: at most 2 steps", 28, GOLD), buff=.3).move_to(RIGHT*3.3+UP*.6)
        self.beat("In the one way machine the native step is a Z rotation by alpha followed by a Hadamard, and the measurement teleports the result onto the next photon. | Two such steps reach any point on the sphere, so any single qubit gate costs at most two photons of the chain.",
                  FadeIn(eq[:3]), [FadeIn(eq[3]), Rotate(vec, -PI/2, about_point=c0)])
        dac = M(r"\mathrm{DAC} = \mathrm{round}\!\left(\frac{\theta \bmod 2\pi}{2\pi}\cdot 65536\right) \bmod 65536", size=36).move_to(DOWN*2.7+RIGHT*2.6)
        dl = T(r"step size $2\pi/65536 \approx 10^{-4}$ rad", 26, MUTED).next_to(dac, UP, .25)
        self.beat("The angle alpha finally becomes a sixteen bit number for a digital to analogue converter. | The word is the angle as a fraction of a full turn, times sixty five thousand five hundred and thirty six, | so the finest step is about one ten thousandth of a radian, far below the phase errors the FDTD analysis will reveal.",
                  None, Write(dac), FadeIn(dl))

        # ---------------------------------------------------------------- 4
        self.sec("Two photons meet: Hong-Ou-Mandel")
        cpl = VGroup()
        for s in (1, -1):
            pts = [[-5, s*1.2, 0], [-2, s*1.2, 0], [-.8, s*.18, 0], [.8, s*.18, 0], [2, s*1.2, 0], [5, s*1.2, 0]]
            cpl.add(VMobject(color=BLUE_, stroke_width=5).set_points_smoothly([np.array(q) for q in pts]))
        cpl.move_to(UP*1.2)
        pA, pB = photon(GOLD).move_to(cpl[0].get_start()), photon(TEAL).move_to(cpl[1].get_start())
        self.beat("Now send one photon into each input of a fifty fifty coupler, at the same moment. | Classically you would expect them to leave by different ports half of the time. | But identical photons always leave together, in the same port. The two ways of leaving separately cancel. This is the Hong Ou Mandel effect.",
                  [Create(cpl), FadeIn(pA), FadeIn(pB)],
                  [pA.animate.move_to(cpl[0].point_from_proportion(.5)), pB.animate.move_to(cpl[1].point_from_proportion(.5))],
                  [pA.animate.move_to(cpl[0].get_end()), pB.animate.move_to(cpl[0].get_end()+DOWN*.12)])
        ax, axg = plot_axes([-3, 3, 1], [0, .6, .25], w=6, h=2.6, xl=r"delay between photons ($\tau$)", yl="", xt=[-2, 0, 2], yt=[])
        axg.add(T("coincidences", 24, MUTED).rotate(PI/2).next_to(ax, LEFT, .2))
        axg.move_to(LEFT*2.8+DOWN*2.0)
        dip = {V: ax.plot(lambda t, V=V: .5*(1-V*math.exp(-t*t)), x_range=[-3, 3], color=c, stroke_width=3) for V, c in [(1, GOLD), (.9, CORAL)]}
        vt = col(M(r"P_{\rm coinc}(0)=\tfrac{1-V}{2}", size=38), T(r"V: visibility, how indistinguishable", 26, MUTED), T(r"gold $V=1$, red $V=0.9$", 26), buff=.3).move_to(RIGHT*3.8+DOWN*1.9)
        self.beat("If we scan the delay between the two photons, the rate of separate exits drops to a dip at zero delay. | How deep the dip goes is the visibility V. Perfectly identical photons give V equal to one and no coincidences at all; | any difference in colour, timing or polarisation makes the photons partly distinguishable and fills the dip in. In the PRAMATRA models, distinguishability enters exactly through V.",
                  [FadeIn(axg), Create(dip[1])], FadeIn(vt), Create(dip[.9]))
        bos = card("bosonic permanent bridge", r"FDTD scattering matrices $S(\lambda)$ are fed into Fock-state amplitudes (permanents)", w=11, color=VIO).move_to(DOWN*.2)
        self.beat("This two photon interference is what makes photonic gates possible at all. | The project connects the two worlds directly: the scattering matrix from FDTD, at each wavelength, is fed into the bosonic permanent that gives the multi photon amplitudes.",
                  [FadeOut(cpl), FadeOut(pA), FadeOut(pB), axg.animate.shift(DOWN*0), FadeOut(vt), FadeOut(axg), FadeOut(dip[1]), FadeOut(dip[.9])], bos)

        # ---------------------------------------------------------------- 5
        self.sec("Where the photons come from: SPDC")
        xt = Rectangle(width=2.6, height=1.3, fill_color=VIO, fill_opacity=.35, stroke_color=VIO).move_to(UP*1.2)
        xl = T(r"$\chi^{(2)}$ crystal (ppKTP)", 26, VIO).next_to(xt, UP, .2)
        pump = Line([-6, 1.2, 0], xt.get_left(), color="#8FA2FF", stroke_width=6)
        pl = T("pump 405 nm", 24, "#8FA2FF").next_to(pump, UP, .15)
        s_ = Line(xt.get_right(), [5.5, 2.2, 0], color=CORAL, stroke_width=4); i_ = Line(xt.get_right(), [5.5, .2, 0], color=CORAL, stroke_width=4)
        sl = T("signal 810 nm", 24, CORAL).next_to(s_.get_end(), UP, .15).shift(LEFT*.9); il = T("idler 810 nm", 24, CORAL).next_to(i_.get_end(), DOWN, .15).shift(LEFT*.9)
        self.beat("Where do the photons come from? | The standard source is spontaneous parametric down conversion. A strong blue pump at four hundred and five nanometres passes through a nonlinear crystal, | and very occasionally one pump photon splits into a pair of photons at eight hundred and ten nanometres, called signal and idler. | Detecting one of them heralds that its twin is there.",
                  None, [FadeIn(xt), FadeIn(xl), Create(pump), FadeIn(pl)], [Create(s_), Create(i_), FadeIn(sl), FadeIn(il)], [Flash(s_.get_end(), color=CORAL), Flash(i_.get_end(), color=CORAL)])
        bog = M(r"|U|^2 - |V|^2 = 1", size=46).move_to(DOWN*1.2)
        bl = T(r"two-mode squeezing: a Bogoliubov transform must keep this commutator", 26, MUTED).next_to(bog, DOWN, .3)
        self.beat("In the language of quantum optics, the source is a two mode squeezer. | Its output is described by two numbers U and V, and the laws of quantum mechanics require that U squared minus V squared equals exactly one. | That gives a sharp test for the source simulation.",
                  None, Write(bog), bl)
        self.wipe()
        t1 = card(r"pump 0.003, 20 pts/$\lambda$", r"$|U|^2=1.01654$, $|V|^2=0.01652$\\ deviation $1.7\times10^{-5}$", w=5.4, color=TEAL, bs=28).move_to(LEFT*3.3+UP*1.4)
        t2 = card(r"pump 0.010, 14 pts/$\lambda$", r"$|U|^2=1.19002$, $|V|^2=0.18784$\\ deviation $2.2\times10^{-3}$: pump depletion", w=5.4, color=GOLD, bs=28).move_to(RIGHT*3.3+UP*1.4)
        self.beat("At a weak pump, the simulated source satisfies the identity to within two parts in a hundred thousand. | At a pump three times stronger the deviation grows to two parts in a thousand. The source attributes this not to the grid, but to pump depletion, which the simple squeezing formula ignores.",
                  t1, t2)
        pv = bars([.7739, .7965, .8869], ["lossless", r"10\% loss", r"50\% loss"], w=6, h=2.4, color=VIO, fmt="%.4f", fs=24).move_to(LEFT*2.2+DOWN*1.9)
        pt = col(T("PPT minimum eigenvalue", 28), T(r"below 1 means entangled", 26, CORAL), T(r"(weak pump, 0.003)", 24, MUTED), buff=.25).move_to(RIGHT*3.8+DOWN*1.8)
        self.beat("Are the pairs actually entangled? The partial transpose test answers that. | Its smallest eigenvalue is zero point seven seven without loss, | and it stays below one even with half of the light lost. In this criterion, below one means entangled.",
                  FadeIn(pt), RT(2, LaggedStart(*[FadeIn(b) for b in pv], lag_ratio=.4)), None)
        self.wipe()
        lam = col(T(r"\textbf{the pump becomes the qubit wavelength}", 30, GOLD), T(r"405 nm pump $\to$ 810 nm pairs: energy conservation, $\omega_p = \omega_s + \omega_i$", 28),
                  T(r"810 nm matches the room-temperature SiN die and silicon single-photon detectors", 28),
                  T(r"1310 nm is the path to cryogenic PNR detectors and the TFLN emitters", 28, MUTED), buff=.4)
        self.beat("Why these colours? | Energy is conserved, so a four hundred and five nanometre pump photon splits into two photons of eight hundred and ten nanometres. | That wavelength suits the room temperature silicon nitride die and cheap silicon single photon detectors, which is why the first prototype uses it. | The thirteen ten nanometre variant is the longer term path, towards cryogenic photon number resolving detectors and erbium emitters.",
                  lam[0], lam[1], lam[2], lam[3])
        self.wipe()
        tls = card("the other source: a spin-photon emitter", r"$^{167}$Er$^{3+}$ in a LiNbO$_3$ cavity; emission-efficiency parameter 0.0385, fitted to a Purcell factor of 177 ($Q=10^5$, $V=0.55\,\mu$m$^3$) from a cited measurement", w=11, color=VIO)
        self.beat("Down conversion is random: a pair appears only sometimes. | The alternative substrate is a single erbium ion in a lithium niobate cavity, which emits on demand. Its model uses an emission efficiency parameter of zero point zero three eight five, fitted to a Purcell factor of one hundred and seventy seven from a published measurement.",
                  None, tls)

        self.closing("To summarise part two. | A qubit of light is one photon in two guides, and loss announces itself. | Couplers and heater driven interferometers rotate it, and FDTD matches the ideal curves to a part in a thousand. | Two photon interference, the Hong Ou Mandel effect, drives every gate, and its visibility V measures distinguishability. | Pairs come from down conversion, and the simulated source passes the squeezing and entanglement checks.",
                     r"dual rail: one photon, two guides; loss is heralded",
                     r"couplers and MZIs: FDTD within $10^{-3}$ of $\cos^2(\phi/2)$",
                     r"HOM interference; visibility $V$ = indistinguishability",
                     r"SPDC source: $|U|^2-|V|^2-1 = 1.7\times10^{-5}$; PPT eigenvalue $<1$")
