from common import *

def tbl(rows, fs=24, buff=(.5, .2), hc=GOLD):
    cells = [[T(c, fs, hc if i == 0 else INK) for c in r] for i, r in enumerate(rows)]
    g = VGroup(*[c for r in cells for c in r]).arrange_in_grid(len(rows), len(rows[0]), buff=buff, col_alignments="l"*len(rows[0]))
    y = (cells[0][0].get_bottom()[1]+cells[1][0].get_top()[1])/2
    g.add(Line([g.get_left()[0], y, 0], [g.get_right()[0], y, 0], color=MUTED, stroke_width=1.5))
    g.cells = cells; return g

def axes(xr, yr, xl=6, yl=3.2, xt=(), yt=(), xlab="", ylab="", fs=20):
    a = Axes(x_range=xr, y_range=yr, x_length=xl, y_length=yl, tips=False, axis_config=dict(color=MUTED, stroke_width=2))
    g = VGroup(a)
    for v, s in xt: g.add(T(s, fs, MUTED).next_to(a.c2p(v, yr[0]), DOWN, .12))
    for v, s in yt: g.add(T(s, fs, MUTED).next_to(a.c2p(xr[0], v), LEFT, .12))
    if xlab: g.add(T(xlab, fs, MUTED).next_to(a.x_axis, DOWN, .5))
    if ylab: g.add(T(ylab, fs, MUTED).rotate(PI/2).next_to(a.y_axis, LEFT, .5))
    g.ax = a; return g

def series(ax, xs, ys, color, r=.06):
    pts = [ax.c2p(x, y) for x, y in zip(xs, ys)]
    return VGroup(VMobject(color=color, stroke_width=3).set_points_as_corners(pts), *[Dot(p, radius=r, color=color) for p in pts])

def tiles(n, m, s=.5, gap=.5):
    """n x m chips (4x4 sites each), centred; returns chips and the seam lines between neighbouring chips"""
    W = 4*s+gap; cs = {}
    for i in range(n):
        for j in range(m):
            c = chip(4, 4, s).move_to([(j-(m-1)/2)*W, ((n-1)/2-i)*W, 0]); cs[i, j] = c
    seams = VGroup()
    for (i, j), c in cs.items():
        if (i, j+1) in cs:
            d = cs[i, j+1]
            for r in range(4): seams.add(DashedLine(c.at((r, 3)), d.at((r, 0)), color=CORAL, stroke_width=2.5, dash_length=.06))
        if (i+1, j) in cs:
            d = cs[i+1, j]
            for k in range(4): seams.add(DashedLine(c.at((3, k)), d.at((0, k)), color=CORAL, stroke_width=2.5, dash_length=.06))
    return VGroup(*cs.values()), seams

class S14(Talk):
    num, title, sub = 14, "Scale-out", "from one 4x4 chip to 64, 256 and thousands of qubits"
    def construct(self):
        self.opening("Part fourteen is scale out: how sixteen qubit sites on one chip could grow to hundreds of logical qubits. | "
                     "This is one of the two central parts of the film. Every number here comes from Monte Carlo simulation and from the algebra of finite geometries. "
                     "No multi chip machine exists, and I will say clearly where the plan is still far from reality.")

        # ---------------- 1. one chip ----------------
        self.sec("What one chip can hold")
        c = chip(4, 4, .8).move_to(LEFT*3.6+DOWN*.2)
        lab = T("one 4x4 chip: 16 sites, 24 link tiles", 24, MUTED).next_to(c, DOWN, .35)
        self.beat("Start with one chip. | Sixteen sites, each a photonic lane in a delay loop, and twenty four nearest neighbour link tiles between them.", None, [FadeIn(c), FadeIn(lab)])
        st = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 1)]
        self.beat("The Steane code, seven one three, protects one logical qubit with seven data qubits. | Laid out with its checks it needs thirteen of the sixteen lanes.",
                  None, RT(1.5, *[a for v in st for a in c.fill(v, GOLD)]))
        anc = [(0, 3), (1, 3), (2, 0), (2, 2), (2, 3), (3, 1)]
        k = side(card("Physical to logical, today", r"one 4x4 chip $\to$ \textbf{1 logical qubit} of distance 3 (Steane [[7,1,3]] on 13 lanes). Simulated failure 0.035 per round at 1\% loss.", 5.6, GOLD), x=.6, y=2.2)
        self.beat("So the honest exchange rate is: one chip, one logical qubit of distance three. | "
                  "At one percent loss per photon, the simulated logical failure is three and a half percent per round. "
                  "That is a demonstration code, not a useful memory. To get distance, we need more chips.", RT(1.5, *[a for v in anc for a in c.fill(v, TEAL)]), k)

        # ---------------- 2. tiling ----------------
        self.sec("Tiling: 4x4 to 64 qubits")
        one = chip(4, 4, .5)
        self.add(one); self.play(FadeIn(one), run_time=.4)
        cs, seams = tiles(2, 2)
        self.beat("Now tile. | Four copies of the chip make a sixty four qubit system, the four by four by four demo of the studio.", one.animate.move_to(cs[0].get_center()), FadeIn(cs[1:], shift=LEFT*.3))
        self.remove(one); self.add(cs)
        sl = T(r"fibre seams", 26, CORAL).next_to(cs, RIGHT, .6)
        self.beat("Between neighbouring chips, the edge sites must be joined by fibre. | Each dashed red line is a seam: a bond of the code that crosses a chip boundary.", None, [Create(seams), FadeIn(sl)])
        sm = card("A seam is not a link tile", r"on chip, a bond loses about 1\%. Through fibre, V-groove and facets, a direct seam loses 5.4\% and adds a 0.28\% sign error.", 6.0, CORAL).to_corner(DR, buff=.35)
        self.play(VGroup(cs, seams, sl).animate.shift(LEFT*3.0), run_time=.6)
        self.beat("And a seam is much worse than an on chip bond. | The model takes five point four percent loss per seam photon, from two facets, a fibre and a V groove, "
                  "plus a sign error of twenty eight hundredths of a percent, a figure taken from the literature.", None, sm)

        a0, b0 = cs[0].at((1, 3)), cs[1].at((1, 0))
        ph = Dot(a0, radius=.09, color=GOLD)
        hd = T(r"herald: arrived, keep", 22, TEAL).next_to(sm, UP, .35).align_to(sm, LEFT)
        self.beat("What does heralding a seam mean? | A photon is sent across the seam. | If it is lost, nothing clicks at the far side, | the controller knows, and it simply tries again with a fresh pair "
                  "before the code ever uses that bond. Loss becomes delay instead of error.",
                  FadeIn(ph), ph.animate.move_to((a0+b0)/2), [ph.animate.set_opacity(.2)], [ph.animate.set_opacity(1).move_to(b0), FadeIn(hd)])
        self.play(FadeOut(ph), FadeOut(hd), run_time=.3)

        # ---------------- 3. 256 ----------------
        self.sec("Sixteen chips: 256 lanes")
        cs16, s16 = tiles(4, 4, .5, .6)
        g = VGroup(cs16, s16).scale(.55).move_to(LEFT*3.4+DOWN*.2)
        self.beat("Grow again: sixteen chips, two hundred fifty six lanes. | A distance eleven surface code fits: one hundred twenty one data qubits, two hundred forty one lanes in all.",
                  FadeIn(cs16, lag_ratio=.05, run_time=2), Create(s16, run_time=2))
        t = tbl([["surface code", "lanes", "chips", "seam bonds"], ["d = 5", "49", "4", r"20\%"], ["d = 7", "97", "7", r"27\%"],
                 ["d = 9", "161", "11", r"27\%"], ["d = 11", "241", "16", r"28\%"]], 24).move_to(RIGHT*3.4+UP*.2)
        self.beat("The table shows how big the seam problem is. | As the code grows across chips, between a fifth and more than a quarter of all its bonds are seams. "
                  "The seam share does not shrink with size, because a planar code cut into square chips always has edges.", t[-1], [FadeIn(x) for x in t[:-1]])

        # ---------------- 4. seam types ----------------
        self.sec("Three kinds of seam")
        A = axes([2, 8, 2], [0, .1, .02], 6.2, 3.6, xt=[(3, "d=3"), (5, "d=5"), (7, "d=7")], yt=[(0, "0"), (.05, "0.05"), (.1, "0.10")],
                 ylab="logical failure").move_to(LEFT*2.7+DOWN*.4)
        d = [3, 5, 7]
        sd = series(A.ax, d, [.0280, .0530, .0830], CORAL); sh = series(A.ax, d, [.0280, .0240, .0110], TEAL); sx = series(A.ax, d, [.0290, .0220, .0070], LIME)
        s0 = series(A.ax, d, [.0290, .0180, .0070], MUTED)
        self.beat("Here is the central result of the scale out study. | Surface codes of distance three, five and seven, cut across chips, one percent on chip loss. "
                  "In grey, the reference: seams as good as on chip bonds. Failure falls with distance, as a code should.", FadeIn(A), Create(s0))
        l1 = T(r"direct fibre: gets \textbf{worse} with $d$", 24, CORAL).move_to(RIGHT*3.9+UP*1.6)
        self.beat("In red, direct fibre seams with five point four percent loss. | Failure goes from two point eight percent at distance three to five point three, then eight point three at distance seven. "
                  "The code gets worse as it gets bigger. That is the signature of being above threshold.", Create(sd), FadeIn(l1))
        l2 = T(r"heralded PG-OCS: 2.8, 2.4, 1.1\%", 24, TEAL).next_to(l1, DOWN, .35).align_to(l1, LEFT)
        l3 = T(r"distilled: 2.9, 2.2, 0.7\%", 24, LIME).next_to(l2, DOWN, .35).align_to(l1, LEFT)
        self.beat("In teal, heralded seams: | the photon crosses through the switch, a detector confirms it arrived, and lost attempts are retried. "
                  "Failure now falls: two point eight, two point four, one point one percent.", Create(sh), FadeIn(l2))
        self.beat("In green, distilled seams, two raw pairs spent per good pair. | Seven tenths of a percent at distance seven, as good as no seam at all, "
                  "and it even survives thirty seven percent seam loss in the model. | The price is the waiting time we saw in part thirteen.", Create(sx), FadeIn(l3), None)
        s10 = series(A.ax, [3, 3+2*(.1-.03)/(.158-.03)], [.0300, .1], CORAL).set_stroke(opacity=.5); s10[-1].set_opacity(0)
        l4 = T(r"direct at 10\% seam loss: d=7 fails 28.2\%", 22, CORAL).next_to(l3, DOWN, .35).align_to(l1, LEFT)
        self.beat("And direct seams are fragile. | At ten percent seam loss instead of five point four, the distance seven code fails twenty eight percent of the time, off the top of this chart.", Create(s10), FadeIn(l4))
        k = card("Lesson", r"never let a code bond cross a raw fibre; herald or distil every seam.", 4.3, GOLD).next_to(l4, DOWN, .45).to_edge(RIGHT, buff=.3)
        self.beat("The lesson is simple: | never let a code bond cross a raw fibre. Herald or distil every seam.", None, k)
        t2 = tbl([["d = 9 surface, 11 chips", "logical failure"], ["one chip (ideal)", "0.0040"], ["direct seam", "0.1150"], ["heralded OCS", "0.0020"], ["distilled OCS", "0.0010"]], 24)
        self.wipe(); t2.move_to(ORIGIN)
        self.beat("At distance nine on eleven chips the contrast is starker. | Direct seams fail eleven and a half percent of the time; heralded, two tenths of a percent; distilled, one tenth.",
                  t2[-1], [FadeIn(x) for x in t2[:-1]])

        # ---------------- 5. QLDPC ----------------
        self.sec("Better codes: bivariate bicycle and QLDPC")
        t3 = tbl([["code", "lanes", "chips", "seams", "lanes per logical"], ["Surface d=11", "241", "16", r"28.0\%", "241"],
                  ["BB [[72,12,6]]", "144", "9", r"57.9\%", "12"], ["BB [[144,12,12]]", "288", "18", r"58.6\%", "24"]], 24).move_to(UP*1.4)
        self.beat("Surface codes spend about two hundred forty lanes for one logical qubit. | Bivariate bicycle codes, a kind of quantum L D P C code, "
                  "store twelve logical qubits in one hundred forty four data qubits, with distance twelve. | Per logical qubit, that is twenty four lanes instead of two hundred forty one.",
                  t3[-1], [FadeIn(x) for x in t3[:-6]], [FadeIn(x) for x in t3[-6:-1]])
        w = card("But they are long-range", r"almost 60\% of their bonds cross chips. With direct seams they fail \textbf{99.6\%} of the time.", 8.5, CORAL).move_to(DOWN*1.8)
        self.beat("The catch is that their checks are long range: | almost sixty percent of the bonds cross a chip boundary. "
                  "With direct seams the simulation finds a ninety nine point six percent failure rate. These codes only make sense with an optical switch that heralds every seam.", None, w)

        # ---------------- 6. threshold ----------------
        self.sec("Circuit-level thresholds at 256 qubits")
        xs = [.001, .002, .004, .006, .008, .010]
        A3 = axes([0, .011, .002], [0, .9, .2], 7.0, 4.2, xt=[(.002, "0.002"), (.006, "0.006"), (.010, "0.010")], yt=[(0, "0"), (.4, "0.4"), (.8, "0.8")],
                  xlab=r"two-qubit error $p_{2q}$", ylab="logical failure").move_to(LEFT*2.4+DOWN*.45)
        S = [("Surface d=5", [0, .0025, .005, .01, .0475, .065], BLUE_), ("Surface d=11", [0, 0, 0, .005, .0175, .0725], TEAL),
             ("BB [[72,12,6]]", [0, 0, .0175, .1275, .2825, .545], VIO), ("BB [[144,12,12]]", [0, 0, .0075, .11, .4375, .835], CORAL)]
        self.beat("Now the full circuit level simulation, with hook errors and the real chip cuts. | Error per two qubit gate on the horizontal axis, logical failure on the vertical.", FadeIn(A3), None)
        leg = VGroup()
        for i, (n, ys, cl) in enumerate(S):
            leg.add(T(n, 22, cl))
        leg.arrange(DOWN, aligned_edge=LEFT, buff=.25).move_to(RIGHT*4.6+UP*1.3)
        self.beat("Surface codes rise slowly. | The bicycle codes stay at zero up to two errors per thousand gates, then climb steeply. "
                  "Above about six per thousand, the big bicycle code fails more often than the small surface code.",
                  [Create(series(A3.ax, xs, S[0][1], BLUE_)), Create(series(A3.ax, xs, S[1][1], TEAL)), FadeIn(leg[:2])],
                  [Create(series(A3.ax, xs, S[2][1], VIO)), Create(series(A3.ax, xs, S[3][1], CORAL)), FadeIn(leg[2:])])
        r3 = card("Regime 3: V = 0.995, today's parts", r"$p_{2q}$ = 2.5e-3 local, 2.8e-3 heralded seam. Fail: surface d=5 0.0025, BB [[72,12,6]] 0.0050.", 3.6, GOLD, bs=24).next_to(leg, DOWN, .45).to_edge(RIGHT, buff=.25)
        self.beat("Where does PRAMATRA sit? | With today's assumed visibility of ninety nine and a half percent, the local gate error is two and a half per thousand, "
                  "and the model gives a quarter of a percent failure for the distance five surface code and half a percent for the seventy two qubit bicycle code. "
                  "Those are inputs we assumed, not measured; part fifteen will show why the real loss is still far above them.", None, r3)

        # ---------------- 6b. sign errors across links ----------------
        self.sec("Silent sign errors: v1 versus v2 links")
        vals = [.4210, .4990, .4930, .0460, .0430, .0350, .0180, .0050, .0010]
        labs = ["v1 d3", "v1 d5", "v1 d7", "v2 d3", "v2 d5", "v2 d7", "v2+flag d3", "v2+flag d5", "v2+flag d7"]
        B = bars(vals, labs, w=11, h=3.2, color=CORAL, fs=18, fmt="%.3f", vmax=.5).move_to(DOWN*.3)
        for b in B[3:6]: b[0].set_fill(BLUE_)
        for b in B[6:]: b[0].set_fill(LIME)
        self.beat("Loss is not the only thing seams and links carry. | A link built from thirteen Hong Ou Mandel merges, the first design, collects sign errors that no detector sees. "
                  "At a merge error of a quarter of a percent, the surface code fails forty two to fifty percent of the time, at every distance.", None, FadeIn(B[:3], lag_ratio=.2))
        self.beat("The second design uses boosted fusion and an emitter, with one merge per link. | Failure drops tenfold, to between three and five percent. | "
                  "And if ninety five percent of the sign errors can be flagged, distance seven reaches one in a thousand. Distance only helps once the links are good.",
                  None, FadeIn(B[3:6], lag_ratio=.2), FadeIn(B[6:], lag_ratio=.2))

        self.sec("Keeping sixteen chips in step")
        yv = [0.0, 0.2, 0.0, 0.2, 94.6]
        B = bars(yv, ["A fixed", "B trench+PLL", "C tunable", "D tunable+trench", "E + timing lock"], w=10, h=3.0, color=VIO, fs=20, fmt="%.1f\\%%", vmax=100).move_to(DOWN*.2)
        B[-1][0].set_fill(LIME)
        self.beat("Tiling also needs every chip to agree on time. | A Monte Carlo of five hundred sixteen chip ensembles, with thermal crosstalk and an hour of drift, | "
                  "gives a yield of zero to two tenths of a percent for every passive and tuned variant, | and ninety four point six percent once an active fibre timing lock better than four tenths of a picosecond is added.",
                  None, FadeIn(B[0]), FadeIn(B[1:4], lag_ratio=.2), FadeIn(B[4]))

        # ---------------- 7. PG(n,q) ----------------
        self.sec("Algebraic scale-out: PG(n,q)")
        g1 = M(r"PG(n,q)=\big(\F_q^{\,n+1}\setminus\{0\}\big)\,/\,\F_q^{*}", size=40).move_to(UP*2.3)
        self.beat("Beyond a few dozen chips, nearest neighbour fibre is not enough. | PRAMATRA uses finite projective geometry to wire chiplets through switch hubs: "
                  "points are chiplets, hyperplanes are hubs, and every pair of chiplets shares a hub.", None, g1)
        rows = [("PG(2,2)", 7, 112, 0, .78, 1.02), ("PG(2,5)", 31, 496, 12, .95, 1.36), ("PG(2,9)", 91, 1456, 60, 1.15, 1.76), ("PG(3,8)", 585, 9360, 384, 2.06, 3.83), ("PG(3,16)", 4369, 69904, 2904, 4.09, 8.87)]
        t4 = tbl([["geometry", "chiplets", "sites", "logical (d=12)", "IL real", "IL pessimistic"]] +
                 [[a, "{:,}".format(b), "{:,}".format(c), str(d), "%.2f dB" % e, "%.2f dB" % f] for a, b, c, d, e, f in rows], 24, buff=(.55, .2)).move_to(DOWN*.6)
        self.beat("Here is the table. | The Fano plane: seven chiplets, one hundred twelve sites, and no logical qubit of distance twelve. | "
                  "The Palomar base P G two five: thirty one chiplets, four hundred ninety six sites, twelve logical qubits. "
                  "P G two nine: ninety one chiplets and sixty logical qubits.",
                  FadeIn(t4[-1]), [FadeIn(x) for x in t4.cells[0]+t4.cells[1]], [FadeIn(x) for x in t4.cells[2]+t4.cells[3]])
        self.beat("Going to three dimensions, P G three eight has five hundred eighty five chiplets and three hundred eighty four logical qubits. | "
                  "And P G three sixteen: four thousand three hundred sixty nine chiplets, almost seventy thousand sites, two thousand nine hundred four logical qubits.",
                  [FadeIn(x) for x in t4.cells[4]], [FadeIn(x) for x in t4.cells[5]])
        hl = SurroundingRectangle(VGroup(t4.cells[5][4], t4.cells[5][5]), color=CORAL, buff=.08)
        nt = T(r"``EXACT'' = the incidence algebra checks out, not hardware.", 24, CORAL).to_edge(DOWN, buff=.35)
        self.beat("Read the loss columns too. | The switch path loss grows with the hub radix: four decibels at the largest size with realistic switches, almost nine with pessimistic ones. "
                  "And the word exact in the source table means the incidence algebra is verified, not that any hardware was.", Create(hl), nt)

        # PG growth picture
        self.wipe()
        lg = [math.log10(r[1]) for r in rows]
        B = bars(lg, [r[0] for r in rows], w=7.6, h=3.4, color=TEAL, fs=22, fmt="%.1f").move_to(LEFT*2.4+DOWN*.6)
        for b, r in zip(B, rows): b[2].become(T("{:,}".format(r[1]), 22).next_to(b[0], UP, .1))
        cap = T(r"chiplets (log scale)", 24, MUTED).next_to(B, UP, .45)
        k2 = side(card("Hub radix", r"PG(2,5): 6; PG(2,9): 10; PG(3,16): 273 ports per hub.", 2.8, TEAL, bs=26), x=3.7, y=1.6)
        self.beat("On a log scale, the geometries span almost three orders of magnitude, | from seven to more than four thousand chiplets, | "
                  "and the hubs grow from radix six to two hundred seventy three. Large hubs are where the switch loss of part thirteen comes back to bite.",
                  [FadeIn(cap), FadeIn(B[0]), FadeIn(B[1])], [FadeIn(B[2]), FadeIn(B[3]), FadeIn(B[4])], k2)

        # ---------------- 8. budget ----------------
        self.sec("The budget for 256 logical qubits")
        sites = [16, 5824, 8736]
        B2 = bars([math.log10(x) for x in sites], ["one chip", "low estimate", "high estimate"], w=6, h=3.2, color=GOLD, fs=24, fmt="%.1f").move_to(LEFT*3.2+DOWN*.5)
        for b, v in zip(B2, sites): b[2].become(T("{:,} sites".format(v), 22).next_to(b[0], UP, .1))
        self.beat("Suppose we want two hundred fifty six logical qubits of distance twelve, plus the T factories that magic states need. | "
                  "The audit estimates five thousand eight hundred twenty four to eight thousand seven hundred thirty six sites.", FadeIn(B2[0]), [FadeIn(B2[1]), FadeIn(B2[2])])
        k3 = side(card("In chiplets", r"364--546 chiplets of 4x4: a PG(3,5) or PG(3,8)-class fabric.", 4.8, GOLD),
                  card("Fibre reservoir", r"[[144,12,12]] with 6 tracks and 8 pool slots: underflow 0.92\%, p99 wait 50 ns.", 4.8, BLUE_), x=1.6, y=2.4)
        self.beat("That is three hundred sixty four to five hundred forty six chiplets, | a fabric of the P G three five or P G three eight class. | "
                  "And the photons have to be there when the code asks: a fibre reservoir of six tracks and eight slots runs dry nine tenths of a percent of the time, with a ninety ninth percentile wait of fifty nanoseconds.",
                  k3[0], None, k3[1])

        # ---------------- 9. verify image ----------------
        self.sec("The 256-qubit verification run")
        im = ImageMobject(os.path.join(DATA, "p14_scaleout256_verify.png"))
        im.scale_to_fit_height(6.3)
        if im.width > 13.4: im.scale_to_fit_width(13.4)
        im.move_to(DOWN*.35)
        self.beat("This is the summary figure of the two hundred fifty six qubit verification, straight from the results folder. | "
                  "It collects the seam comparison, the threshold sweeps and the logical C N O T across the Palomar switch, all of it simulated.", FadeIn(im), None)
        self.beat("One result to note: | twelve parallel logical C N O T gates between two bicycle code blocks across the switch fail a quarter of a percent of the time with heralded seams, "
                  "and never in the run with distilled seams.", None, None)

        self.closing("To remember from part fourteen. | One four by four chip holds one logical qubit of distance three. | "
                     "Seams decide everything: direct fibre makes codes worse with distance; heralded and distilled seams make them better. | "
                     "Bicycle codes cut the lanes per logical qubit by ten, but need the switch for their long range bonds. | "
                     "And two hundred fifty six logical qubits would need roughly four to five hundred chiplets wired as a projective geometry.",
                     r"1 chip = 1 logical qubit (d=3); 16 chips fit a d=11 surface code.",
                     r"Direct seams: 2.8 $\to$ 8.3\% failure as $d$ grows. Heralded: 2.8 $\to$ 1.1\%.",
                     r"BB [[144,12,12]]: 24 lanes per logical, 58.6\% seams: needs the OCS.",
                     r"256 logical qubits: 5,824--8,736 sites, 364--546 chiplets (simulated plan).")
