from common import *

MAN = json.load(open(os.path.join(DATA, "p04_sin810.json")))   # pramatra_asic/out/pramatra_4x4_sin810.json
MCOL = [VIO, BLUE_, GOLD, CORAL, LIME, TEAL]
MNAME = ["1: Benes WINC OCS", "2: link tile", "3: Grice tile", "4: read MZI", "5: racetrack", "D: Sinai QRNG"]

def die(S=6.2, c=ORIGIN):
    """the sin810 die drawn from its manifest: die outline, optical nets W->E, heaters, pads"""
    k = S/MAN["die_um"][0]; P = MAN["pins"]
    def at(x, y): return np.array(c)+np.array([(x-2500)*k, (y-2500)*k, 0])
    out = Rectangle(width=S, height=S, stroke_color=MUTED, stroke_width=2.5, fill_color=PANEL, fill_opacity=1).move_to(c)
    nets = VGroup()
    for i, n in enumerate(MAN["optical_nets"]):
        W = [p for p in n if p.startswith("W") and p in P]; E = [p for p in n if p.startswith("E") and p in P]
        g = VGroup()
        for j, w in enumerate(W):
            e = E[j] if j < len(E) else None
            a = at(*P[w]); b = at(*P[e]) if e else at(*P[n[1]]) if n[1] in P else a+RIGHT
            mid = (a+b)/2
            g.add(VMobject(color=MCOL[i % 6], stroke_width=2.2).set_points_smoothly([a, a*.4+mid*.6+UP*.0, mid, b*.4+mid*.6, b]))
        nets.add(g)
    ht = VGroup(*[Line(at(v[0], v[2]), at(v[1], v[2]), color=CORAL, stroke_width=5) for v in MAN["heaters"].values()])
    pads = VGroup(*[Square(.09, stroke_width=0, fill_color=GOLD, fill_opacity=.9).move_to(at(*P[p])) for p in P if p.startswith("pad.")])
    vg = VGroup(*[Rectangle(width=.12, height=.06, stroke_width=0, fill_color=INK, fill_opacity=.8).move_to(at(*P[p])) for p in P if len(p) == 3 and p[0] in "WE"])
    return VGroup(out, nets, ht, pads, vg)

class S04(Talk):
    num, title, sub = 4, "The PIC ASIC", "materials, PDK, tiles, GDSII and the 4x4 floorplan"
    def construct(self):
        self.opening("Part four. We now turn the physics into a chip: a photonic integrated circuit, laid out as a die of five by five millimetres. We will meet the materials, the design kits, the five macros on the die, the GDSII layout, its sign off checks, and how the four by four grid maps onto it.")

        # ---------------------------------------------------------------- 1
        self.sec("Materials and design kits")
        mats = VGroup(
            card("silicon nitride", r"Si$_3$N$_4$ in SiO$_2$, 810 nm, low loss, passive; TiN heaters", w=3.7, color=TEAL, bs=26),
            card("silicon on insulator", r"FD-SOI and GF Fotonix kits, 1310 nm; strong confinement", w=3.7, color=BLUE_, bs=26),
            card("lithium niobate", r"TFLN for the OCS MZI; LiNbO$_3$ for fast electro-optic phase", w=3.7, color=VIO, bs=26)).arrange(RIGHT, buff=.35).move_to(UP*1.2)
        self.beat("A photonic chip is made from a guiding material with a high refractive index, embedded in glass. | The room temperature design uses silicon nitride, which has low loss at eight hundred and ten nanometres and is driven only by heaters. | The thirteen ten variant uses silicon on insulator, with design kits for FD SOI and Global Foundries Fotonix. | And thin film lithium niobate supplies the fast electro optic switching, for the optical circuit switch and for feed forward.",
                  None, mats[0], mats[1], mats[2])
        pdk = card("process design kits as data", r"FD-SOI, GF Fotonix and SiN PDKs are JSON files, with a 3D trapezoidal mode solver (FDE) for the real sidewall angle", w=11, color=GOLD).move_to(DOWN*2.0)
        self.beat("In this project each design kit is a plain JSON file: layer stack, widths, bend radii and indices. | A three dimensional mode solver then computes the guided modes for the real trapezoidal sidewalls, rather than idealised rectangles.",
                  pdk, Indicate(pdk))

        # ---------------------------------------------------------------- 2
        self.sec("The die")
        D = die(6.6, LEFT*2.9+DOWN*.35)
        info = col(T(r"$5.0\times5.0$ mm die, variant \texttt{sin810}", 28),
                   T(r"20-channel V-groove array, 127 $\mu$m pitch", 28),
                   T(r"%d pads, %.1f mm of waveguide" % (MAN["pads"], MAN["total_wg_mm"]), 28),
                   T(r"guide width %.2f $\mu$m, bend radius %d $\mu$m" % (MAN["guide_width_um"], MAN["R_bend_um"]), 28), buff=.35).move_to(RIGHT*3.6+UP*.9)
        self.beat("Here is the eight ten nanometre die, drawn directly from its layout manifest. | It is five millimetres on a side. Light enters and leaves through a twenty channel fibre V groove array on each edge, at the standard pitch of one hundred and twenty seven microns. | There are thirty one electrical pads, and about one hundred and twenty five millimetres of waveguide in total, with a guide width of zero point four eight microns.",
                  FadeIn(D[0]), [FadeIn(D[4]), FadeIn(info[0]), FadeIn(info[1])], [FadeIn(D[3]), FadeIn(info[2]), FadeIn(info[3])])
        self.beat("Now the optical nets appear, one colour per macro. | Every macro has its own fibres, independently addressable, with no serial chain between them. | That matters for testing: one bad macro does not hide the others. | The red bars are the titanium nitride heaters, two hundred and forty microns long.",
                  None, RT(3, LaggedStart(*[Create(n) for n in D[1]], lag_ratio=.3)), None, FadeIn(D[2]))
        cnt = MAN["counts"]
        cb = bars([cnt[k] for k in ["edge_couplers", "trenches", "heaters", "winc_couplers", "crossings", "ocs_mzi", "photodiodes"]],
                  ["edge cpl", "trenches", "heaters", "WINC cpl", "crossings", "OCS MZI", "PDs"], w=6.2, h=2.6, color=TEAL, fmt="%d", fs=20).move_to(RIGHT*3.6+DOWN*2.0)
        self.beat("The manifest also counts what is on the die: forty edge couplers, forty thermal trenches, twenty heaters, thirteen switch couplers, ten crossings, six switch interferometers and four photodiodes.",
                  [info.animate.shift(UP*.4), FadeIn(cb)])

        # ---------------------------------------------------------------- 3
        self.sec("Five macros")
        D2 = die(5.4, LEFT*3.6+DOWN*.45); self.add(D2[0], D2[4]); self.play(FadeIn(D2[1]), FadeIn(D2[2]), run_time=.6)
        mm = [card(r"1: Bene\v{s} WINC OCS (W01--04)", r"non-blocking $4\times4$, 3 stages, 6 MZIs, 12 heaters of 240 $\mu$m, 2 crossings at 90$^\circ$", w=6.2, color=VIO, hs=26, bs=24),
              card("2: link tile (W05--08)", r"passive, path-matched 4-mode link tile, calibrated with FDTD", w=6.2, color=BLUE_, hs=26, bs=24),
              card("3: Grice tile (W09--16)", r"8-mode 75\% boosted type-II CZ fusion, $U_8 = (H_4^{\rm even}\oplus H_4^{\rm odd})\,P_8$", w=6.2, color=GOLD, hs=26, bs=24),
              card("4: read / feed-forward MZI (W17--18)", r"push-pull; 1.5 mm GSG EO section on soi1310, 240 $\mu$m heater on sin810", w=6.2, color=CORAL, hs=26, bs=24),
              card("5: loss racetrack (W19)", r"$R = 45\,\mu$m; the sources give 26.3 mm and 27.27 mm for its length", w=6.2, color=LIME, hs=26, bs=24)]
        for m in mm: m.move_to(RIGHT*3.4+UP*.2)
        def show(i):
            return [D2[1][j].animate.set_stroke(opacity=1 if j == i else .15) for j in range(len(D2[1]))]
        def anims(i, prev):
            a = [FadeIn(mm[i])] + ([FadeOut(prev)] if prev else []) + show(i)
            return a, (Indicate(mm[i][0], color=MCOL[i]) if i != 4 else Indicate(mm[i][1][1], color=CORAL))
        self.beat("Let us zoom into the macros one at a time. | Macro one is a four by four Benes optical circuit switch: three stages of switch interferometers, six of them, with twelve heaters and two right angle crossings. It is non blocking: any input can reach any output.", *anims(0, None))
        self.beat("Macro two is the link tile, the fusion gate between two sites. | It is passive and path matched, and its geometry was calibrated with FDTD so that it needs no trimming power at all.", *anims(1, mm[0]))
        self.beat("Macro three is the Grice boosted fusion tile, with eight modes. | Its unitary is two four mode Hadamards, one on the even modes and one on the odd modes, followed by a fixed permutation. This is the seventy five percent gate.", *anims(2, mm[1]))
        self.beat("Macro four is the read tile, a push pull interferometer that sets the measurement angle. | On the thirteen ten die it has a one and a half millimetre electro optic section; on the eight ten die, a two hundred and forty micron heater.", *anims(3, mm[2]))
        self.beat("Macro five is a racetrack resonator of forty five micron radius, used to measure propagation loss. | One caveat: the generator script gives its length as twenty six point three millimetres, and the monograph and the manifest as twenty seven point two seven. The film flags such disagreements rather than hiding them.", *anims(4, mm[3]))
        prev = mm[4]
        qr = card("zone D: Sinai-billiard QRNG (W00); zone E: PCM", r"hexagonal cell $a = 30\,\mu$m with a disc of $r = 22.8\,\mu$m; process-control couplers at $L_{50}$, $L_{100}$", w=6.2, color=TEAL, hs=26, bs=24).move_to(RIGHT*3.4+UP*.2)
        self.beat("Two more zones complete the die. | Zone D is a quantum random number generator: light bounces chaotically inside a hexagonal Sinai billiard, thirty microns across, with a disc in the middle. | Zone E holds process control monitors, simple couplers of known length that tell us how the foundry run turned out.",
                  [FadeOut(prev), FadeIn(qr)] + [n.animate.set_stroke(opacity=1) for n in D2[1]], None, None)

        # ---------------------------------------------------------------- 3b
        self.sec("Getting light on and off the chip")
        tri = VGroup(*[Polygon([-5.5, y-.05, 0], [-2.2, y-.02, 0], [-2.2, y+.02, 0], [-5.5, y+.05, 0], fill_color=BLUE_, fill_opacity=.9, stroke_width=0) for y in (1.9, 2.85, 3.8)]).move_to(LEFT*3.3+UP*1.2)
        tri[1].stretch(1.6, 1)
        fib = Circle(.75, color=MUTED, stroke_width=2).move_to(tri.get_left()+LEFT*.9)
        g1 = MAN["gate1_upgrades"]
        tl = col(T(r"\textbf{trident edge coupler}", 28, BLUE_), T(r"3 tapered tips, side pitch %.2f $\mu$m" % g1["trident_side_pitch_um"], 26),
                 T("spreads the mode to match a fibre", 26, MUTED), buff=.25).move_to(RIGHT*3.2+UP*1.4)
        self.beat("Light has to get from a fibre, with a core of several microns, into a guide less than half a micron wide. | The die uses trident edge couplers: three tapered tips side by side, less than a micron apart, | which together spread the guided mode out until it matches the fibre.",
                  None, [FadeIn(fib), FadeIn(tri)], FadeIn(tl))
        mx = Rectangle(width=1.3, height=1.3, color=TEAL, stroke_width=3, fill_color=TEAL, fill_opacity=.25).move_to(LEFT*3.3+DOWN*1.9)
        arms = VGroup(Line(mx.get_left()+LEFT*1.4, mx.get_right()+RIGHT*1.4, color=BLUE_, stroke_width=5), Line(mx.get_top()+UP*1.0, mx.get_bottom()+DOWN*1.0, color=BLUE_, stroke_width=5))
        ml = col(T(r"\textbf{MMI crossing at 90$^\circ$}", 28, TEAL), T(r"multimode section %.1f $\mu$m wide, taper %.1f $\mu$m" % (g1["mmi_crossings"]["wm_um"], g1["mmi_crossings"]["lt_um"]), 26),
                 T("the beam refocuses as it crosses", 26, MUTED), buff=.25).move_to(RIGHT*3.2+DOWN*1.8)
        self.beat("Where two guides must cross, a plain intersection would scatter light into the other guide. | The crossings are multimode interference sections instead: the guide widens, the light self images and refocuses in the middle, | and passes straight through with very little leaking sideways. These are the crossings the four inner sites depend on.",
                  None, [FadeIn(arms), FadeIn(mx)], FadeIn(ml))
        self.wipe()
        rb = bars([.7811, .9988], [r"$R_{\min}=6.7\,\mu$m", r"$R_{\min}=27\,\mu$m"], w=5, h=2.6, color=GOLD, fmt="T = %.4f", fs=24, vmax=1).move_to(LEFT*3+DOWN*.6)
        rt = T("why the bend radius matters (OCS sensitivity sweep)", 30).move_to(UP*2.4)
        rs = col(T(r"tight bends radiate light away", 28), T(r"design: bends of %d $\mu$m" % MAN["R_bend_um"], 28), T(r"DRC floor: %d $\mu$m" % MAN["R_min_drc_um"], 28), T(r"edge roughness of 4 nm: crosstalk $-18.1$ dB", 26, CORAL), buff=.3).move_to(RIGHT*3.4+DOWN*.4)
        self.beat("Bends are the other silent loss. | In the switch sensitivity sweep, a minimum bend radius of six point seven microns transmits only seventy eight percent of the light, | while twenty seven microns transmits ninety nine point nine percent. | So the die uses bends of thirty five microns, and the design rules forbid anything below twenty five. Sidewall roughness matters too: four nanometres of it raise the switch crosstalk to minus eighteen decibels.",
                  rt, FadeIn(rb[0]), FadeIn(rb[1]), FadeIn(rs))

        # ---------------------------------------------------------------- 3c
        self.sec("Two dies, one architecture")
        hd = VGroup(T(r"\phantom{x}", 26), T(r"\textbf{sin810}", 28, TEAL), T(r"\textbf{soi1310}", 28, BLUE_))
        rows = [["wavelength", "810 nm", "1310 nm"], ["guides", r"Si$_3$N$_4$ in SiO$_2$", "SOI/SiN hybrid"], ["phase", r"TiN heaters (240 $\mu$m)", r"EO section (1.5 mm GSG)"],
                ["temperature", "room temperature", r"with 2 K PNR detectors (FT path)"], ["role", "Phase-1 prototype", "fault-tolerance path"]]
        tb = VGroup(*[T(c, 26, MUTED if j == 0 else INK) for r in rows for j, c in enumerate(r)])
        tbl = VGroup(*hd, *tb).arrange_in_grid(len(rows)+1, 3, buff=(.6, .35), col_alignments="lcc").move_to(DOWN*.2)
        self.beat("The same architecture is generated for two dies. | The eight ten die is passive nitride with heaters, at room temperature: that is the Phase one prototype. | The thirteen ten die adds fast electro optic phase shifters, and is the path toward remote, two kelvin photon number resolving detectors, which fault tolerance will need.",
                  FadeIn(VGroup(*hd)), RT(2, LaggedStart(*[FadeIn(VGroup(*tb[3*i:3*i+3])) for i in range(5)], lag_ratio=.3)), Indicate(VGroup(*tb[9:15])))

        # ---------------------------------------------------------------- 4
        self.sec("From design to GDSII")
        im = ImageMobject(os.path.join(DATA, "p04_layout.png")); im.height = 5.2; im.move_to(LEFT*2.3+DOWN*.4)
        cap = T(r"generated layout (R/pramatra/pramatra\_asic\_layout.png)", 22, MUTED).next_to(im, DOWN, .15)
        self.beat("The layout is not drawn by hand. A Julia generator writes the GDSII file, the binary format that foundries accept, polygon by polygon. | Here is the rendered layout that the generator produces.",
                  None, [FadeIn(im), FadeIn(cap)])
        rg = col(T(r"\textbf{reprogrammable GDSII}", 28, GOLD), T(r"53\,918 bytes, 832 polygons", 26), T(r"read back and extracted:", 26, MUTED),
                 T(r"304 waveguide polygons (median 0.840 $\mu$m)", 24), T(r"44 coupler zones, 64 bilayer crossings", 24), T(r"20 heaters of 240 $\mu$m", 24), buff=.22).move_to(RIGHT*4.3+UP*.4)
        self.beat("There is also a reprogrammable variant, generated from a high level project description. | It is a fifty four kilobyte file of eight hundred and thirty two polygons. | To make sure the file says what we meant, it is read back and its geometry extracted: three hundred and four waveguide polygons, forty four coupler zones, sixty four crossings and twenty heaters. Those extracted couplers then go straight into FDTD, as we will see in part five.",
                  rg[0], rg[1], RT(2, LaggedStart(*[FadeIn(x) for x in rg[2:]], lag_ratio=.4)))
        self.wipe()
        stg = VGroup(*[Rectangle(width=1.6, height=2.2, stroke_color=VIO, stroke_width=2, fill_color=PANEL, fill_opacity=1) for _ in range(4)]).arrange(RIGHT, buff=.35).move_to(UP*1)
        for i, s in enumerate(stg): s.add(T("stage %d" % (i+1), 22, MUTED).move_to(s))
        lab = T(r"WINC switch: 0.032 dB per stage", 30).next_to(stg, UP, .35)
        sw = bars([.032, .128, 2.19], ["1 stage", "4 stages", "136 ports"], w=6, h=2.2, color=VIO, fmt="%.3f dB", fs=22).move_to(DOWN*2.1)
        self.beat("A word on the switch macro, because it reappears in scale out. | Each WINC stage costs about zero point zero three two decibels, so four stages cost zero point one three decibels. | Scaled up to one hundred and thirty six ports, the model predicts two point one nine decibels.",
                  None, [FadeIn(lab), LaggedStart(*[FadeIn(s) for s in stg], lag_ratio=.2)], FadeIn(sw))

        # ---------------------------------------------------------------- 5
        self.sec("Sign-off: DRC and LVS")
        ck = VGroup(card("DRC", "0 violations over 27 rules", w=3.4, color=TEAL), card("LVS", "0 violations", w=3.4, color=TEAL),
                    card("bends", r"$R_{\min} \ge 29/34\,\mu$m", w=3.4, color=TEAL), card("planted faults", "7 of 7 caught", w=3.4, color=TEAL)).arrange_in_grid(2, 2, buff=.35).move_to(UP*.8)
        self.beat("Before a layout goes to a foundry it is signed off. | Design rule checking in KLayout finds zero violations over twenty seven rules. | Layout versus schematic finds zero mismatches. | Every bend stays above the minimum radius. | And to test the checker itself, seven faults were planted in the layout, and all seven were caught.",
                  None, ck[0], ck[1], ck[2], ck[3])
        cc = card("but: an assumed deck", r"the 27 rules are an \emph{assumed} MPW deck (\texttt{rules.drc}), not a foundry deck; the generator's ``foundry-ready'' is stronger than the evidence", w=11, color=CORAL).move_to(DOWN*2.3)
        self.beat("Now the honest caveat. | These rules are an assumed multi project wafer deck written for this project, not a real foundry's deck. The generator calls the layout foundry ready; the evidence supports only ready for a foundry's own checks.",
                  None, cc)

        self.wipe()
        todo = col(T(r"\textbf{still required before a real sign-off}", 30, GOLD),
                   T(r"full 3D FDTD of the 8-mode shuffle in the Grice tile", 28), T("full 3D FDTD of the trident edge-coupler taper", 28),
                   T("GHz radio-frequency model of the electro-optic section", 28),
                   T(r"Sinai QRNG: needs Cu mirrors and active photodiodes, which a passive MPW does not offer", 28, CORAL, w=11), buff=.4).move_to(DOWN*.2)
        self.beat("The monograph is also explicit about what the checks do not yet cover. | The eight mode shuffle inside the Grice tile, | the trident taper, | and the electro optic section at gigahertz frequencies all still need full three dimensional simulation. | And the random number generator needs copper mirrors and active photodiodes, which a passive multi project wafer does not offer. On the first run it is a layout, not a working device.",
                  todo[0], todo[1], todo[2], todo[3], todo[4])

        # ---------------------------------------------------------------- 6
        self.sec("The 4x4 floorplan")
        g = chip(4, 4, s=1.15).move_to(LEFT*3.2+DOWN*.3)
        sl = VGroup(*[T("s%d" % (4*r+c), 18, MUTED).next_to(g.N[(r, c)], UR, .02) for r in range(4) for c in range(4)])
        self.beat("Finally, how does the four by four grid of part one map onto this die? | Logically there are sixteen sites and twenty four link tiles. | Each site is a photonic lane that waits in a fibre delay loop between operations. The delay coils are off chip, ten to forty nanoseconds of fibre; the on chip racetrack is only for loss calibration.",
                  None, [Create(g.nodes), FadeIn(sl)], Create(g.edges))
        mp = col(T(r"this MPW die carries \textbf{one} of each tile:", 28),
                 T(r"%d link tile, %d boosted tile, %d read tile" % (cnt["link_tiles"], cnt["boosted_tiles"], cnt["read_tiles"]), 28, GOLD),
                 T(r"plus the $4\times4$ Bene\v{s} switch", 28), T(r"a test vehicle for every building block", 26, MUTED), buff=.35).move_to(RIGHT*3.4+UP*.6)
        self.beat("The first multi project wafer die does not hold twenty four link tiles. | According to its manifest, it carries one link tile, one boosted tile and one read tile, plus the four by four switch. | It is a test vehicle: measure each building block once, calibrate the models, and only then replicate.",
                  mp[0], [FadeIn(mp[1]), FadeIn(mp[2])], FadeIn(mp[3]))
        ln = [g.E[frozenset(e)] for e in [((0, 0), (0, 1)), ((1, 1), (1, 2)), ((2, 2), (3, 2))]]
        self.beat("In the full machine, each link of the grid is an instance of macro two or macro three, | and photons from the four crossing sites in the middle route to the edge through the low loss crossings. | Part five now asks the most important question of all: do these tiles really do what the matrices say? For that, we solve Maxwell's equations.",
                  [l.animate.set_stroke(GOLD, 6) for l in ln], g.paint([[(1, 1), (1, 2), (2, 1), (2, 2)]], [CORAL]), None)

        self.closing("To sum up part four. | The die is five by five millimetres of silicon nitride or silicon, with a twenty channel fibre array on each edge. | It holds five independently addressable macros: the Benes switch, the link tile, the Grice tile, the read interferometer and a loss racetrack, plus a random number generator. | The GDSII is generated by code and read back to check it. | It passes DRC and LVS, but against an assumed rule deck, not a foundry's.",
                     r"$5\times5$ mm die; 20-fibre V-groove arrays; 31 pads",
                     r"5 independent macros: Bene\v{s} OCS, link, Grice, read MZI, racetrack",
                     r"GDSII generated by code, read back and extracted",
                     "DRC/LVS clean, against an assumed 27-rule deck")
