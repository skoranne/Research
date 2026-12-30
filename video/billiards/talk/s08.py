"""Part 8: the control chip, the whole device in simulation, what the review found, what may be claimed; closing of the film.
Numbers: facts.md part 8 and LaTeX/billiards_pic.tex (Sections "The Complete Device in Simulation", "Security", Conclusion);
frames from LaTeX/billiard_key_frames.txt, session from LaTeX/billiards_session.txt, registers from LaTeX/billiards_tab_regs.tex."""
from common import *

# ---------------- helpers of this part ----------------
_TT = {"\\": r"\symbol{92}", "{": r"\symbol{123}", "}": r"\symbol{125}", "_": r"\symbol{95}", "<": r"\symbol{60}", ">": r"\symbol{62}", "^": r"\symbol{94}", "~": r"\symbol{126}",
       "|": r"\symbol{124}", '"': r"\symbol{34}", "%": r"\%", "&": r"\&", "#": r"\#", "$": r"\$", " ": "~"}
def tt(s):
    """raw text -> body of a \\texttt with true typewriter glyphs and fixed spaces"""
    return "".join(_TT.get(c, c) for c in s)
def mono(s, size=20, color=INK, hide=False):
    """one typewriter line in a fixed line box: its text starts at x = 0 and the box is centred on y = 0, whatever the letters (shift it afterwards)"""
    m = Tex(r"\texttt{[g%s}" % tt(s), font_size=size, color=color); g = m[0]
    m.shift(-np.array([g[1].get_right()[0], g.get_center()[1], 0])); g.remove(g[0], g[1])
    if hide: g.set_fill(opacity=0)
    return m
class Type(Animation):
    """typewriter for a mono() line: the glyphs appear one by one during the part [a, b] of the run time"""
    def __init__(s, m, a=0.0, b=1.0, **k): s.ab = (a, b); super().__init__(m, rate_func=linear, **k)
    def interpolate_mobject(s, alpha):
        a, b = s.ab; G = s.mobject[0].submobjects; n = int(round(min(max((alpha-a)/(b-a), 0), 1)*len(G)))
        for i, g in enumerate(G): g.set_fill(opacity=1 if i < n else 0)
def late(m, a=.5, b=1.0): return FadeIn(m, shift=UP*.12, rate_func=squish_rate_func(smooth, a, b))       # fade in during the part [a, b] of the run time
def gone(m, a=0.0, b=.3): return FadeOut(m, rate_func=squish_rate_func(smooth, a, b))
def go(m, p, q, a=0.0, b=1.0):
    """m travels from p to q during the part [a, b] of the run time"""
    m.move_to(p); return m.animate(rate_func=squish_rate_func(linear, a, b)).move_to(q)
def byte(s, color=INK, edge=MUTED):
    r = RoundedRectangle(corner_radius=.08, width=.86, height=.62, stroke_color=edge, stroke_width=2, fill_color=PANEL, fill_opacity=1)
    return VGroup(r, Tex(r"\texttt{%s}" % s, font_size=28, color=color))
def rows_of(g, n):
    """rows of a grid() with n columns: [heading with its line, row 1, row 2, ...]"""
    return [VGroup(*g[0:n+1])] + [VGroup(*g[n+1+i*n:n+1+(i+1)*n]) for i in range((len(g)-n-1)//n)]
def cross(p, s=.2, w=6): return VGroup(Line(p+s*(UL), p+s*(DR)), Line(p+s*(UR), p+s*(DL))).set_stroke(CORAL, w)
def screen(color=MUTED, w=6.0, h=4.0): return RoundedRectangle(corner_radius=.12, width=w, height=h, stroke_color=color, stroke_width=1.5, fill_color="#0A0F1C", fill_opacity=1)

HASH = "5c3bd875447813a02c1c0fa21885391591dfc3397ab05602f987b870eb5c8797"
S1 = [("> enroll helper.bin", "c"), ("208 bytes of helper data in helper.bin", "o"), ("ok  [13.409 ms, 4.60 mJ]", "k"), ("> auth open door 7", "c"), (HASH, "h"), ("ok  [13.728 ms, 4.60 mJ]", "k"),
      ("> power", "c"), ("ok  [13.757 ms, 4.60 mJ]", "k"), ("> ambient 85", "c"), ("ok  [13.757 ms, 4.60 mJ]", "k"), ("> ! auth open door 7", "c"), ("no key  [13.866 ms, 4.60 mJ]", "e")]
S2 = [("> lockdown", "c"), ("ok  [13.884 ms, 4.60 mJ]", "k"), ("> keygen helper.bin", "c"), ("ok  [41.886 ms, 8.93 mJ]", "k"), ("> auth open door 7", "c"), (HASH, "h"), ("ok  [42.215 ms, 8.93 mJ]", "k"),
      ("> zeroize", "c"), ("ok  [42.280 ms, 8.93 mJ]", "k"), ("> ambient 25", "c"), ("> chip B", "c"), ("ok  [42.418 ms, 8.93 mJ]", "k"), ("> ! keygen helper.bin", "c"),
      ("reading does not fit the helper data  [70.290 ms, 19.02 mJ]", "e")]
CODE = ["bk_dev dev = { .transfer = my_spi,", "               .wait = my_wait };", "if (bk_open(&dev) != BK_OK) no_chip();", "bk_lockdown(&dev, 1, 1);", "if (bk_keygen(&dev, helper, n) != BK_OK)",
        "    refuse();       /* wrong chip or data */", 'bk_derive(&dev, "disk", 4, disk_key);', "bk_zeroize(&dev);   /* key no longer needed */"]
API = [("open", "checks the identification"), ("enroll", "once per chip: returns the helper data"), ("keygen", "after each power-up: the same key again"), ("derive", "a secret for a given purpose"),
       ("auth", "the answer to a challenge"), ("random", "hashed shot noise"), ("selftest", "tests hash and noise source"), ("lockdown", "freezes the settings until reset"), ("zeroize", "erases the key")]
REG = [("0x00", "ID", "identification, ASCII BK02"), ("0x02", "CMD", "starts a command: 1 enrol, 2 key, 4 answer, ..."), ("0x03", "STATUS", "ready, busy, locked, key present, step, cavity"),
       ("0x04", "ERR", "cause of a failure, ten flags"), ("0x05", "IRQ", "done, error, lock lost"), ("0x11", "SCAN", "laser positions, largest misfit"),
       ("0x12", "SCAN\\_MON", "best position, misfit found"), ("0x15", "FIFO", "input and result, 4 bytes at a time"), ("0x1C", "LOCKDOWN", "freezes settings, forbids enrolment")]


class S08(Talk):
    num, title, sub = 8, "Control chip, security and what remains", "the whole device in simulation, what the review found, what may be claimed"
    _b = Talk.beat          # (not called as .beat(...) with a variable: tts.py reads the first argument of every such call as a literal)
    def beat(self, text, *anims, tail=.25, rt=1.3): S08._b(self, text, *anims, tail=tail, rt=rt)       # shorter pause between beats: this part is long
    def construct(self):
        self.opening("The photonic chip cannot make a key by itself: something has to run it. "
                     "This last part shows the control chip and its software, runs the whole device in simulation, "
                     "and asks what a review of the design found, and what may be claimed.")

        # ---------------------------------------------------------------- three layers
        self.sec("Three layers")
        def layer(x, head, sub, items, color, note):
            r = RoundedRectangle(corner_radius=.15, width=3.3, height=3.5, stroke_color=color, stroke_width=3, fill_color=PANEL, fill_opacity=1).move_to([x, .75, 0])
            g = VGroup(r, T(r"\textbf{%s}" % head, 30, color).move_to([x, 2.1, 0]), T(sub, 22, MUTED).move_to([x, 1.65, 0]),
                       VGroup(*[T(i, 21) for i in items]).arrange(DOWN, buff=.2).move_to([x, .25, 0]), T(note, 20, MUTED).move_to([x, -1.3, 0]))
            g.set_z_index(3); r.set_z_index(2); return g
        hb = layer(-5.2, "Host", "a program in C", ["application", "driver"], GOLD, "compiled C code")
        cb = layer(0, "Control chip", "Verilog", ["serial port, registers", "sequencer, laser lock", "phase fit, rounding", "hash, check, key memory"], TEAL, "as it would be synthesised")
        pb = layer(5.2, "Photonic chip", "a model", ["laser, ring, four ovens", "4 cavities, 24 shifters", "10 receivers, 20 converters"], BLUE_, "cavity fields from the wave solver")
        ar = lambda a, b, y: Arrow([a, y, 0], [b, y, 0], buff=0, color=MUTED, stroke_width=2.5, max_tip_length_to_length_ratio=.12)
        w = VGroup(ar(-3.5, -1.7, 1.0), ar(-1.7, -3.5, .3), ar(1.7, 3.5, 1.0), ar(3.5, 1.7, .3))
        gl = VGroup(T("serial port", 20, MUTED).move_to([-2.6, 1.32, 0]), T("results", 20, MUTED).move_to([-2.6, -.02, 0]),
                    T("heater settings", 20, MUTED).move_to([2.6, 1.32, 0]), T("readings", 20, MUTED).move_to([2.6, -.02, 0]))
        self.beat("The device has three layers. A host runs a program in C. | A control chip, written in Verilog, runs the ovens, the laser and the phase shifters. | "
                  "And the photonic chip is a model, whose cavity fields come from the wave solver.",
                  hb, [cb, w[0], w[1], gl[0], gl[1]], [pb, w[2], w[3], gl[2], gl[3]])
        def pk(color, wd=.5):
            m = RoundedRectangle(corner_radius=.05, width=wd, height=.26, stroke_width=0, fill_color=color, fill_opacity=1); m.set_z_index(1); return m
        cmd, ans = pk(GOLD), pk(TEAL); heat = [pk(CORAL, .16) for _ in range(6)]; light = [Dot(radius=.08, color=BLUE_).set_z_index(1) for _ in range(10)]
        note = pill("only results of operations with the key go back to the host", TEAL, 24).move_to([0, -2.5, 0])
        self.beat("A command travels down as a frame on the serial port. | The control chip sets the heaters, | light comes back through ten receivers, | "
                  "and only the result of an operation with the key returns to the host.",
                  RT(2.4, go(cmd, [-3.9, 1, 0], [-1.3, 1, 0])),
                  RT(2.0, *[go(m, [1.4, 1, 0], [3.8, 1, 0], i*.1, .5+i*.1) for i, m in enumerate(heat)]),
                  RT(2.4, *[go(m, [3.8, .3, 0], [1.4, .3, 0], i*.05, .55+i*.05) for i, m in enumerate(light)]),
                  [RT(2.4, go(ans, [-1.3, .3, 0], [-3.9, .3, 0])), late(note, .3, .9)])

        # ---------------------------------------------------------------- sequencer: one key as a timeline
        self.sec("The sequencer")
        X0, Y, sc = -6.0, 1.1, 12/27.4; tp = (27.4-12.5)/32; tc = (12.5-6-4*tp)/4      # one laser position and one calibration, from the two times of the paper (12.5 ms with 4 positions, 27.4 ms with 36)
        cur = [X0]; ov, ca, po, span = [], [], [], []
        def seg(wd, color):
            r = Rectangle(width=wd*sc-.03, height=.7, stroke_width=0, fill_color=color, fill_opacity=1).move_to([cur[0]+wd*sc/2, Y, 0]); cur[0] += wd*sc; return r
        for c in range(4):
            a = cur[0]; ov.append(seg(1.5, CORAL)); ca.append(seg(tc, VIO)); po.append(VGroup(*[seg(tp, BLUE_) for _ in range(21 if c == 0 else 5)])); span.append(a)
        frame = Rectangle(width=12.12, height=.84, stroke_color=MUTED, stroke_width=1.5).move_to([0, Y, 0])
        ttl = T("one key: 27.4 ms", 28, GOLD).move_to([X0, Y+.78, 0], LEFT)
        def leg(color, s): return VGroup(Square(.22, stroke_width=0, fill_color=color, fill_opacity=1), T(s, 22)).arrange(RIGHT, buff=.15)
        lg = VGroup(leg(CORAL, "oven on, wait 1.5 ms"), leg(VIO, "calibrate six phase shifters"), leg(BLUE_, "one position of the laser")).arrange(RIGHT, buff=.6).move_to([1.3, 2.85, 0])
        cl = [VGroup(T("cavity %d" % (c+1), 22, MUTED), T("%d positions" % (21 if c == 0 else 5), 22, BLUE_)) for c in range(4)]
        cl[0].arrange(RIGHT, buff=.25).move_to([span[0]+.03, Y-.6, 0], UL)
        for c in (1, 2, 3): cl[c].arrange(DOWN, buff=.12, aligned_edge=LEFT).move_to([span[c]+.03, Y-.6, 0], UL)
        self.beat("The heart of the control chip is a sequencer. This bar is one key: twenty seven point four milliseconds. | For each cavity it turns on the oven and waits one and a half milliseconds. | "
                  "It calibrates the six phase shifters. | Then it reads the cavity at several positions of the laser: twenty one for the first cavity, | "
                  "and five for each of the others.",
                  [frame, ttl], [ov[0], lg[0]], [ca[0], lg[1]],
                  [RT(3.5, LaggedStart(*[FadeIn(t, shift=DOWN*.2) for t in po[0]], lag_ratio=.5)), late(lg[2], 0, .3), late(cl[0], .5, .9)],
                  [RT(3.5, LaggedStart(*[FadeIn(m, shift=DOWN*.2) for c in (1, 2, 3) for m in (ov[c], ca[c], *po[c])], lag_ratio=.4)), late(VGroup(*cl[1:]), .5, .9)])
        det = row(pill("seven settings of the shifters", BLUE_, 22), pill("fit the phases", BLUE_, 22), pill("project on 42 directions", BLUE_, 22), pill("misfit to the helper data", CORAL, 22), buff=.55).move_to([0, -1.5, 0])
        da = VGroup(*[arrow(det[i].get_right(), det[i+1].get_left()) for i in range(3)]); bt = po[0][8]
        lead = DashedLine(bt.get_bottom(), [bt.get_x(), det.get_top()[1]+.05, 0], color=MUTED, stroke_width=2)
        best = T("best", 20, TEAL).next_to(bt, UP, .12)
        hs = row(pill("whole numbers of the four cavities", BLUE_, 22), pill("SHA-256", VIO, 22), pill("key", GOLD, 24), buff=.7).move_to([0, -1.5, 0])
        ha = VGroup(*[arrow(hs[i].get_right(), hs[i+1].get_left()) for i in range(2)])
        self.beat("At every position it fits the phases, projects the matrix on forty two stored directions, and computes the misfit to the helper data. | The best position counts. | "
                  "At the end, all whole numbers are hashed into the key.",
                  [RT(2.6, LaggedStart(*[FadeIn(m, shift=RIGHT*.2) for m in (det[0], da[0], det[1], da[1], det[2], da[2], det[3])], lag_ratio=.4)), Create(lead, rate_func=squish_rate_func(smooth, 0, .3))],
                  [bt.animate.set_fill(TEAL), best], [FadeOut(det), FadeOut(da), FadeOut(lead), hs, ha])
        syn = row(pill("about 250 000 gates", MUTED, 22), pill("7600 flip-flops", MUTED, 22), pill("clock 50 MHz (assumed)", MUTED, 22), pill("place and route, timing, process: open", CORAL, 22), buff=.35).move_to([0, -2.9, 0])
        self.beat("Synthesis gives about two hundred and fifty thousand gates.", [syn[0], syn[1], syn[2], late(syn[3], .5, 1)])

        # ---------------------------------------------------------------- frames
        self.sec("Registers and frames")
        top = T("27 registers of 32 bits behind the serial port (SPI)", 26, MUTED).move_to([1.6, 2.8, 0])
        bx = lambda i: -4.3+i*.98
        wf = VGroup(*[byte(s).move_to([bx(i), 1.5, 0]) for i, s in enumerate("82 00 00 00 04".split())]); wf[0][0].set_stroke(GOLD, 3); wf[4][1].set_color(GOLD)
        wl = T(r"\textbf{write}", 26, GOLD).move_to([-6.1, 1.5, 0])
        bits = VGroup(*[Tex(r"\texttt{%s}" % b, font_size=26, color=CORAL if i == 0 else MUTED) for i, b in enumerate("10000010")]).arrange(RIGHT, buff=.1).move_to([bx(0), .7, 0])
        l1 = T(r"address \texttt{0x02} = \texttt{CMD}; top bit 1: a write", 22, GOLD).move_to([-3.1, .7, 0], LEFT)
        l2 = T("data: command 4, answer a challenge", 24).move_to([bx(4)+.75, 1.5, 0], LEFT)
        self.beat("The host sees none of this. It sees twenty seven registers of thirty two bits behind the serial port. | A frame is five bytes. The first is the address, and its top bit marks a write. | "
                  "Four bytes of data follow. This frame writes four to the command register: answer a challenge.",
                  top, [RT(2.6, LaggedStart(*[FadeIn(b, shift=RIGHT*.4) for b in wf], lag_ratio=.3)), late(wl, 0, .3), late(bits, .5, .8), late(l1, .6, 1)], [l2, Indicate(wf[4], color=GOLD)])
        yM, yS = -1.0, -1.85
        rf = VGroup(*[byte(s, INK if i == 0 else MUTED).move_to([bx(i), yM, 0]) for i, s in enumerate("03 00 00 00 00 00".split())]); rf[0][0].set_stroke(TEAL, 3)
        rb = VGroup(*[byte(s, TEAL, TEAL).move_to([bx(i+2), yS, 0]) for i, s in enumerate("00 00 00 11".split())])
        rl = T(r"\textbf{read}", 26, TEAL).move_to([-6.1, -.25, 0]); hl_ = T("host", 20, MUTED).move_to([-6.1, yM, 0]); cl_ = T("chip", 20, MUTED).move_to([-6.1, yS, 0])
        em = T("empty", 20, MUTED).move_to([bx(1), yS, 0])
        l3 = T(r"\texttt{STATUS} = \texttt{0x11}: ready, key present", 24, TEAL).move_to([bx(5)+.75, yS, 0], LEFT)
        l4 = T(r"address \texttt{0x03} = \texttt{STATUS}; top bit 0: a read", 22, TEAL).move_to([bx(0)-.43, -2.7, 0], LEFT)
        self.beat("A read has one empty byte in between, | then four bytes come back. Here the status register says: ready, and a key is present.",
                  [RT(2.2, LaggedStart(*[FadeIn(b, shift=RIGHT*.4) for b in rf], lag_ratio=.3)), late(rl, 0, .3), late(hl_, 0, .3), late(l4, .3, .7), late(em, .6, 1)],
                  [RT(2.2, LaggedStart(*[FadeIn(b, shift=LEFT*.4) for b in rb], lag_ratio=.3)), late(cl_, 0, .3), late(l3, .6, 1)])
        self.wipe()
        tab = grid([["Addr.", "Name", "Content"]] + [[r"\texttt{%s}" % a, r"\texttt{%s}" % n, c] for a, n, c in REG], 21, buff=(.4, .2)); tab.move_to([-3.2, .35, 0]); tr_ = rows_of(tab, 3)
        foot = T("9 of the 27 registers", 20, MUTED).next_to(tab, DOWN, .3)
        hl = RoundedRectangle(corner_radius=.06, width=tab.width+.3, height=.42, stroke_color=GOLD, stroke_width=2.5, fill_color=GOLD, fill_opacity=.12).move_to([tab.get_x(), tr_[8].get_y(), 0])
        ST = [(r"write the input to \texttt{FIFO}", "host 95 6e 65 70 6f", 8), (r"write the command to \texttt{CMD}", "host 82 00 00 00 04", 2), (r"wait for the flag in \texttt{IRQ}", "host 05 00 00 00 00 00  chip 00 00 00 00", 5),
              (r"look at \texttt{ERR}", "host 04 00 00 00 00 00  chip 00 00 00 00", 4), (r"read the result from \texttt{FIFO}", "host 15 00 00 00 00 00  chip 75 d8 3b 5c", 8)]
        sx = tab.get_right()[0]+.75
        st = [VGroup(T(r"\textbf{%d}\ \ %s" % (i+1, s), 22, GOLD).move_to([sx, 2.35-i*.95, 0], LEFT), mono(f, 17, INK).shift([sx+.32, 1.98-i*.95, 0])) for i, (s, f, _) in enumerate(ST)]
        nev = pill("the host never sees a phase shifter", TEAL, 22); nev.move_to([sx+nev.width/2, -2.75, 0])
        mv = lambda k: hl.animate.move_to([tab.get_x(), tr_[ST[k][2]].get_y(), 0])
        self.beat("To run a command, the host writes its input to the data register, | writes the number of the command, | waits for the interrupt flag, | looks at the error register, | "
                  "and reads the result. It never sees a phase shifter.",
                  [tab, foot, hl, st[0]], [mv(1), st[1]], [mv(2), st[2]], [mv(3), st[3]], [mv(4), st[4], late(nev, .5, 1)], rt=1.0)

        # ---------------------------------------------------------------- driver
        self.sec("The driver in C")
        pan = screen(w=6.5, h=3.9).move_to([-3.55, .85, 0]); cd = [mono(l, 19, hide=True).shift([-6.5, 2.35-.42*i, 0]) for i, l in enumerate(CODE)]
        pc = T("a normal start", 20, MUTED).next_to(pan, DOWN, .2)
        calls = grid([["Call", "Effect"]] + [[r"\texttt{bk\_%s}" % a, b] for a, b in API], 21, buff=(.35, .19)); calls.move_to([3.4, .05, 0]); cr = rows_of(calls, 2)
        un = T("the user supplies two functions: send a frame, wait", 22, MUTED).move_to([3.4, 2.8, 0])
        on = lambda *i: [cr[k].animate.set_color(GOLD) for k in i]
        self.beat("A small library in C wraps the registers. | It needs two functions from its user: one that sends a frame and one that waits.",
                  [pan, pc, calls], [RT(3.2, Type(cd[0], 0, .5), Type(cd[1], .55, 1)), late(un, 0, .3)])
        self.beat("A normal start: open the chip, freeze the settings, | make the key again from the helper data, | derive a key for one purpose, and erase the device key when it is no longer needed.",
                  RT(2.6, Type(cd[2], 0, .5), Type(cd[3], .6, 1), on(1, 8)), RT(2.4, Type(cd[4], 0, .6), Type(cd[5], .65, 1), on(3)), RT(4.0, Type(cd[6], 0, .4), Type(cd[7], .55, .95), on(4, 9)))

        # ---------------------------------------------------------------- session
        self.sec("A session at the command line")
        pan = screen(w=9.1, h=6.0).move_to([-2.25, -.15, 0]); pc = T("session with the simulated device, slightly shortened; in brackets: simulated time and energy of the ovens", 18, MUTED).move_to([-.2, -3.45, 0])
        kc = {"c": GOLD, "o": INK, "k": MUTED, "e": CORAL, "h": TEAL}
        def lines(L): return [mono(s, 22, kc[k], hide=(k == "c")).shift([-6.55, 2.45-.4*i, 0]) for i, (s, k) in enumerate(L)]
        A, B = lines(S1), lines(S2); SX = 4.75
        def stat(y, label):
            r = RoundedRectangle(corner_radius=.1, width=3.5, height=1.0, stroke_color=MUTED, stroke_width=1.5, fill_color=PANEL, fill_opacity=1).move_to([SX, y, 0]); return VGroup(r, T(label, 20, MUTED).move_to([SX, y+.24, 0]))
        YS = dict(chip=2.3, temp=1.15, key=0, set=-1.15, ans=-2.3); V = {}
        def sw(k, s, color, a=.6, b=1.0, size=28):
            new = T(s, size, color).move_to([SX, YS[k]-.16, 0]); old = V.get(k); V[k] = new; m = (a+b)/2 if old is not None else a
            return [FadeIn(new, rate_func=squish_rate_func(smooth, m, b))] + ([FadeOut(old, rate_func=squish_rate_func(smooth, a, m))] if old is not None else [])
        def run(Ls, i, j, a=0.0, b=1.0):
            m = a+(b-a)*.6; return [Type(Ls[i], a, m)] + [FadeIn(Ls[k], rate_func=squish_rate_func(smooth, m, b)) for k in range(i+1, j+1)]
        sb = [stat(YS["chip"], "chip"), stat(YS["temp"], "surroundings"), stat(YS["key"], "key in the chip"), stat(YS["set"], "settings"), stat(YS["ans"], "answer to ``open door 7''")]
        self.beat("Every call can also be typed. This is a session with the simulated device. | Enrolment: the chip reads its four cavities and returns two hundred and eight bytes of helper data, which are public. | "
                  "Then it answers a challenge.",
                  [pan, pc, *sb, sw("chip", "A", GOLD, 0, 1), sw("temp", r"25\,$^\circ$C", INK, 0, 1), sw("key", "none", MUTED, 0, 1), sw("set", "open", INK, 0, 1)],
                  [RT(3.0, run(A, 0, 2), sw("key", "present", TEAL))], [RT(2.4, run(A, 3, 5), sw("ans", r"\texttt{5c3bd875\,...\,eb5c8797}", TEAL, size=22))])
        self.beat("Then the power is lost, | and the surroundings go to eighty five degrees. | The same question now gets: no key.",
                  [RT(1.6, run(A, 6, 7), sw("key", "none", CORAL))], [RT(1.8, run(A, 8, 9), sw("temp", r"85\,$^\circ$C", CORAL))], [RT(2.0, run(A, 10, 11))])
        self.beat("The host freezes the settings | and hands the helper data back. The chip makes the key again, | and the answer is the same. | "
                  "The key is erased, and another chip tries these helper data. | It is refused: the reading does not fit.",
                  [RT(1.8, [gone(m, 0, .25) for m in A], run(B, 0, 1, .3, 1), sw("set", "frozen", TEAL))], [RT(2.6, run(B, 2, 3), sw("key", "present", TEAL))],
                  [RT(2.2, run(B, 4, 6), Indicate(V["ans"], color=GOLD, rate_func=squish_rate_func(there_and_back, .6, 1)))],
                  [RT(3.6, run(B, 7, 8, 0, .3), Type(B[9], .35, .55), run(B, 10, 11, .6, 1), sw("key", "none", MUTED, .15, .3), sw("temp", r"25\,$^\circ$C", INK, .45, .55), sw("chip", "B", CORAL, .8, 1), sw("set", "open", INK, .8, 1))],        # another chip, just powered up: its settings are not frozen, so it still names the misfit
                  [RT(2.4, run(B, 12, 13))])

        # ---------------------------------------------------------------- the whole device in simulation
        self.sec("The whole device in simulation")
        cap = T("C driver, Verilog control chip, model of the photonic chip", 24, MUTED).move_to([1.4, 2.85, 0])
        tab = grid([["Step", "Result"], [r"Enrolment at $25\,^\circ$C", "12.5 ms"], ["Answer to a challenge", r"11 $\mu$s"],
                    [r"Key again at 85 and $-40\,^\circ$C, after loss of power", "same answers; 27.4 ms; misfit at most 0.0081"], ["One bit of the helper data changed", "refused by the check"],
                    ["64 random bytes", r"196 $\mu$s"], ["Enrolment after the lock-down", "refused"], ["Another chip with these helper data", "refused; misfit 0.080 (limit 0.03)"]], 23, buff=(.6, .26)).move_to([0, .35, 0])
        tr_ = rows_of(tab, 2); okp = pill("all 15 steps of the test program: as expected", TEAL, 24).move_to([0, -2.6, 0])
        self.beat("The test program has fifteen steps, and all give the expected result. | Enrolment takes twelve and a half milliseconds. | "
                  "After a loss of power the key comes back, at eighty five and at minus forty degrees, in twenty seven point four milliseconds. | "
                  "One changed bit of helper data is refused by the check, | and another chip is refused with a misfit of zero point zero eight, far above the limit of zero point zero three.",
                  [cap, tr_[0], okp], [tr_[1], tr_[2]], tr_[3], [tr_[4], tr_[5], tr_[6]], tr_[7])
        self.wipe()
        en = [(16, CORAL), (2, VIO), (12, GOLD), (7, MUTED)]; bw, by = 11/37, 1.2; cur = [-5.5]; bars = []
        for v, c in en: bars.append(Rectangle(width=v*bw-.04, height=.8, stroke_width=0, fill_color=c, fill_opacity=1).move_to([cur[0]+v*bw/2, by, 0])); cur[0] += v*bw
        et = T(r"energy of one key at $-40\,^\circ$C: 37 mJ, without the control chip", 28, GOLD).move_to([0, 2.45, 0])
        el = [T("ovens 16 mJ", 24, CORAL).next_to(bars[0], DOWN, .2), T("ring 2 mJ", 22, VIO).next_to(bars[1], DOWN, .75), T("phase shifters, up to 12 mJ", 24, GOLD).next_to(bars[2], DOWN, .2),
              T("laser, amplifiers, converters: about 7 mJ (assumed)", 22, MUTED).next_to(bars[3], UP, .2).align_to(bars[3], RIGHT)]
        rl2 = Line(bars[1].get_bottom(), el[1].get_top()+UP*.05, color=VIO, stroke_width=2)
        good = card("fine for", "a tool, a cartridge or a server module that starts a few times a day", w=5.2, color=TEAL, hs=24, bs=24).move_to([-3.3, -1.55, 0])
        bad = card("too much for", "a chip that runs on harvested power", w=5.2, color=CORAL, hs=24, bs=24).move_to([3.3, -1.55, 0]).align_to(good, UP)
        cav = T(r"What was run: two simulated chips at $-40$, 25 and $85\,^\circ$C. It shows that the parts work together under the assumptions; it gives no failure rate.", 22, CORAL, w=12.4).move_to([0, -3.3, 0])
        self.beat("A key at minus forty degrees costs thirty seven millijoules, most of it for the ovens and the phase shifters. | "
                  "That is fine for a module that starts a few times a day, and too much for harvested power. | "
                  "Keep in mind what was run: two simulated chips at three temperatures. That shows that the parts work together under our assumptions. It gives no failure rate.",
                  [RT(8, LaggedStart(*[GrowFromEdge(b, LEFT) for b in bars], lag_ratio=.8, rate_func=squish_rate_func(smooth, .1, .7))), late(et, 0, .12), late(el[0], .2, .3), late(el[2], .4, .5), late(VGroup(el[1], rl2), .55, .65), late(el[3], .7, .8)],
                  [good, bad], cav)

        # ---------------------------------------------------------------- five rules
        self.sec("Five rules")
        vault = RoundedRectangle(corner_radius=.2, width=4.6, height=4.3, stroke_color=TEAL, stroke_width=3, fill_color=PANEL, fill_opacity=1).move_to([-4.3, .55, 0])
        vt = T(r"\textbf{control chip}", 24, TEAL).move_to([-4.3, 2.35, 0])
        p_r, p_w, p_k = pill("raw readings", BLUE_, 22).move_to([-5.0, 1.65, 0]), pill("whole numbers", BLUE_, 22).move_to([-5.0, .95, 0]), pill("key", GOLD, 24).move_to([-5.0, .25, 0])
        p_m = pill("misfit", CORAL, 22).move_to([-5.0, -.45, 0]); p_ml = T("after the lock-down", 18, MUTED).next_to(p_m, RIGHT, .2)
        p_l = pill("limit of the misfit: 0.05, fixed", GOLD, 20).move_to([-4.3, -1.15, 0])
        port = Rectangle(width=.26, height=.9, stroke_color=MUTED, stroke_width=2, fill_color=BG, fill_opacity=1).move_to([-2.0, .95, 0]); p_p = T("serial port", 20, MUTED).next_to(port, RIGHT, .15)
        wire = Line([-3.95, .95, 0], [-2.13, .95, 0], color=MUTED, stroke_width=3); wx = cross(np.array([-3.0, .95, 0]))
        hx = Table(a=.5, r=.76, c=[-6.0, -2.6, 0], w=2.5); hc = cross(np.array([-6.0, -2.6, 0]), .3); ht = T("empty matrix: refused", 22, CORAL).move_to([-5.3, -2.6, 0], LEFT)
        ta = Arrow([-2.9, 3.25, 0], [-2.9, 2.72, 0], buff=0, color=CORAL, stroke_width=4, max_tip_length_to_length_ratio=.35); tl = T("tamper", 20, CORAL).move_to([-2.1, 3.05, 0])
        RU = ["raw readings, whole numbers and the key have no path to the serial port", "a cavity whose matrix is empty is refused",
              "the largest accepted misfit has a fixed limit of 0.05; a register can lower it, not raise it", "a tamper input erases the key at once", "once the settings are frozen, the misfit itself is kept back"]
        rules = col(*[VGroup(T(r"\textbf{%d}" % (i+1), 28, GOLD), T(r, 25, w=5.6)).arrange(RIGHT, buff=.3, aligned_edge=UP) for i, r in enumerate(RU)], buff=.42).move_to([3.75, .3, 0])
        self.beat("Five rules protect the key. | One: raw readings, whole numbers and the key have no path to the serial port. | Two: a cavity whose matrix is empty is refused. | "
                  "Three: the largest accepted misfit has a fixed limit of zero point zero five. | Four: a tamper input erases the key at once. | "
                  "Five: once the settings are frozen, the misfit itself is kept back. | Rules two, three and five are there because a review of our own design found two holes.",
                  [vault, vt, p_r, p_w, p_k, port, p_p], [rules[0], wire, wx], [rules[1], hx, hc, ht], [rules[2], p_l], [rules[3], ta, tl, Indicate(p_k, color=CORAL, scale_factor=1.3)], [rules[4], p_m, p_ml],
                  [rules[i][0].animate.set_color(CORAL).scale(1.4) for i in (1, 2, 4)])

        # ---------------------------------------------------------------- review 1: the known key
        self.sec("The review: a known key")
        gx = lambda v: -5.5+100*v; gy = -1.9
        axis = Line([gx(0), gy, 0], [gx(.11), gy, 0], color=MUTED, stroke_width=3)
        tk = VGroup(*[VGroup(Line([gx(v), gy-.1, 0], [gx(v), gy+.1, 0], color=MUTED, stroke_width=2), T(s, 20, MUTED).move_to([gx(v), gy-.35, 0])) for v, s in ((0, "0"), (.03, "0.03"), (.05, "0.05"), (.10, "0.10"))])
        al = T("misfit", 20, MUTED).next_to(axis, RIGHT, .15)
        zg = Line([gx(0), gy, 0], [gx(.015), gy, 0], color=TEAL, stroke_width=12); zb = Line([gx(.061), gy, 0], [gx(.11), gy, 0], color=CORAL, stroke_width=12)
        zgl = T("right chip, laser within 3 GHz: at most 0.015", 20, TEAL).move_to([gx(0), gy-.95, 0], LEFT); zbl = T("helper data of another chip: 0.061 or more", 20, CORAL).move_to([gx(.085), gy-.95, 0])
        tri = Triangle(color=GOLD, fill_color=GOLD, fill_opacity=1, stroke_width=0).scale(.16).rotate(PI).move_to([gx(.03), gy+.26, 0])
        slab = T("limit, set by a register", 20, GOLD); slab.add_updater(lambda m: m.next_to(tri, UP, .08)); slab.update()
        self.beat("The first finding. In an earlier version, one register alone set the largest accepted misfit.", [axis, tk, al, zg, zb, zgl, zbl, tri, slab])
        cvt = Table(a=.8, r=.76, c=[-5.9, 1.7, 0], w=3); cvt.poly.set_fill("#0A0F1C"); cvx = cross(np.array([-5.9, 1.7, 0]), .45); cvl = T("light blocked", 20, CORAL).move_to([-5.9, .7, 0])
        h0 = M("H=0", size=36).move_to([-3.7, 1.7, 0]); zs = mono("0 0 0 0 0 0 ... 0", 22).shift([-1.95, 1.7, 0]); zl = T("whole numbers: all zero", 20, MUTED).move_to([-.9, 2.15, 0])
        hd = mono("0 0 0 0 0 0 ... 0", 22, GOLD).shift([-1.95, .5, 0]); hdl = T("helper data from the host: zeros", 20, GOLD).move_to([-.9, .1, 0])
        sha = pill("SHA-256", VIO, 22).move_to([1.8, 1.7, 0]); kk = box(T("key known to the attacker", 22, CORAL), CORAL, buff=.2).move_to([4.95, 1.7, 0])
        c1, c2, c3, c4 = arrow([-5.0, 1.7, 0], [-4.3, 1.7, 0]), arrow([-3.1, 1.7, 0], [-2.1, 1.7, 0]), arrow([.25, 1.7, 0], [1.2, 1.7, 0]), arrow([2.55, 1.7, 0], [kk.get_left()[0], 1.7, 0])
        c5 = arrow([-.9, .7, 0], [-.9, 1.5, 0], GOLD)
        wall = Line([gx(.05), gy-.15, 0], [gx(.05), gy+.95, 0], color=CORAL, stroke_width=7); wlb = T("fixed in the chip: 0.05", 20, CORAL).next_to(wall, UP, .1)
        rfx = cross(np.array([-2.6, 1.7, 0]), .22); rft = T("empty matrix: refused", 20, CORAL).move_to([-3.4, 2.6, 0])
        self.beat("Somebody could block the light, so that the matrix is empty, supply helper data of zeros, | and open the limit. | "
                  "The chip then hashed whole numbers that were all zero, and gave a key that the attacker knows.",
                  [RT(3.5, late(cvt, 0, .2), late(cvx, .1, .3), late(cvl, .1, .3), late(VGroup(c1, h0), .3, .5), late(VGroup(hd, hdl), .7, 1))],
                  [RT(1.6, tri.animate.move_to([gx(.107), gy+.26, 0]).set_fill(CORAL))], [RT(3.0, late(VGroup(c2, zs, zl, c5), 0, .3), late(VGroup(c3, sha), .3, .6), late(VGroup(c4, kk), .6, 1))])
        self.beat("Now an empty matrix is refused, | and the limit is fixed in the chip. The register can lower it, but not raise it.",
                  [rfx, rft, kk.animate.set_opacity(.25), VGroup(c3, c4, sha, zs, zl).animate.set_opacity(.25)],
                  [RT(3.0, late(wall, 0, .25), late(wlb, 0, .25), tri.animate(rate_func=squish_rate_func(smooth, .3, 1)).move_to([gx(.03), gy+.26, 0]).set_fill(GOLD))])
        slab.clear_updaters()

        # ---------------------------------------------------------------- review 2: the oracle
        self.sec("The review: the misfit is an oracle")
        hbx = box(T(r"\textbf{host}", 24, CORAL), CORAL, buff=.34).move_to([-5.7, 2.2, 0]); cbx = box(T(r"\textbf{chip}", 24, TEAL), TEAL, buff=.34).move_to([-1.0, 2.2, 0])
        hbx.set_z_index(3); hbx[0].set_z_index(2); cbx.set_z_index(3); cbx[0].set_z_index(2)
        a1, a2 = [Arrow(a, b, buff=0, color=MUTED, stroke_width=3, tip_length=.2) for a, b in (([-4.95, 2.4, 0], [-1.75, 2.4, 0]), ([-1.75, 2.0, 0], [-4.95, 2.0, 0]))]
        a1l = T("helper data, one offset moved", 20, GOLD).move_to([-3.35, 2.72, 0]); a2l = T("misfit", 20, CORAL).move_to([-3.35, 1.72, 0])
        NT = 14; xs = [-6.2+.47*i for i in range(NT)]; yc, hh = -1.05, 2.8
        tru = [.28, -.38, .11, -.25, .41, -.07, .35, -.32, .20, -.43, .05, .37, -.17, .27]; G = [ValueTracker(0) for _ in range(NT)]
        trk = VGroup(*[VGroup(Line([x, yc-hh/2, 0], [x, yc+hh/2, 0], color=MUTED, stroke_width=1.5), Line([x-.1, yc-hh/2, 0], [x+.1, yc-hh/2, 0], color=MUTED, stroke_width=1.5),
                              Line([x-.1, yc+hh/2, 0], [x+.1, yc+hh/2, 0], color=MUTED, stroke_width=1.5)) for x in xs])
        def place(m, i): m.move_to([xs[i], yc+hh*G[i].get_value(), 0]).set_color(TEAL if abs(G[i].get_value()-tru[i]) < .004 else GOLD)
        dots = VGroup(*[Dot(radius=.09, color=GOLD) for _ in range(NT)])
        for i, d in enumerate(dots): place(d, i); d.add_updater(lambda m, i=i: place(m, i))
        tcap = T("offsets in the helper data, one grid step each (14 of the 42 of one cavity)", 20, MUTED).move_to([-3.15, -2.9, 0])
        MX, MB, MH = 1.6, -2.45, 3.2
        def mis(): return sum(((G[i].get_value()-tru[i]+.5) % 1-.5)**2 for i in range(NT))/NT
        mo = Rectangle(width=.8, height=MH, stroke_color=MUTED, stroke_width=2).move_to([MX, MB+MH/2, 0]); mf = Rectangle(width=.74, height=1, stroke_width=0, fill_color=CORAL, fill_opacity=.9)
        def mup(m): h = max(.03, MH*min(mis()/.12, 1)); m.stretch_to_fit_height(h); m.move_to([MX, MB+h/2, 0])
        mup(mf); mf.add_updater(mup)
        mt = T("misfit", 22, CORAL).move_to([MX, MB+MH+.3, 0]); m0 = T("0", 20, MUTED).move_to([MX+.65, MB, 0])
        mn = VGroup(Line([MX+.4, MB+MH*.0833/.12, 0], [MX+.55, MB+MH*.0833/.12, 0], color=MUTED, stroke_width=2), T("0.083: no relation", 18, MUTED).move_to([MX+.65, MB+MH*.0833/.12, 0], LEFT))
        self.beat("The second finding is the misfit itself. Helper data come from outside, | and the misfit says how well they fit.",
                  [hbx, cbx, a1, a1l, trk, dots, tcap], [a2, a2l, mo, mf, mt, m0, mn])
        def sweep(i, a, b, keys=None):
            keys = keys or [0, -.5, .5, tru[i]]; f = squish_rate_func(linear, a, b); kx = np.linspace(0, 1, len(keys))
            return UpdateFromAlphaFunc(G[i], lambda m, t: m.set_value(float(np.interp(f(t), kx, keys))), rate_func=linear)
        q1 = [pk(GOLD, .3) for _ in range(4)]; q2 = [pk(CORAL, .3) for _ in range(4)]
        fc = col(T("in our model", 22, MUTED), T("about 6500 requests", 24, GOLD), T("3 minutes", 24, GOLD), T("all 21 laser positions", 24, GOLD), T("to 0.04 of a step", 24, GOLD), buff=.3).move_to([5.3, -.6, 0])
        self.beat("So a host can take one offset, move it a little, ask for a key, and read the misfit. Where the misfit is smallest, the offset fits. | "
                  "Number by number, it finds them all. In our model, about six thousand five hundred requests, three minutes, give the offsets of one cavity at all twenty one laser positions.",
                  [RT(8, sweep(0, .05, 1), *[go(q, [-5.6, 2.4, 0], [-1.1, 2.4, 0], k*.24, k*.24+.12) for k, q in enumerate(q1)],
                      *[go(q, [-1.1, 2.0, 0], [-5.6, 2.0, 0], k*.24+.12, k*.24+.24) for k, q in enumerate(q2)])],
                  [RT(11, *[sweep(i, (i-1)/13*.55, i/13*.55) for i in range(1, NT)], late(fc[0], .1, .2), late(fc[1], .25, .35), late(fc[2], .45, .55), late(fc[3], .6, .7), late(fc[4], .8, .9))])
        on_ = T(r"The offsets at the frequency of enrolment are public anyway. Those at the other frequencies are not: how many secret bits they cost has not been counted.", 22, CORAL, w=12.6).move_to([0, -3.3, 0])
        self.beat("The offsets at the frequency of enrolment are public anyway. Those at the other frequencies are not, and we have not counted how many secret bits they cost.", [FadeOut(tcap), on_])
        for d in dots: d.clear_updaters()
        mf.clear_updaters(); self.remove(*G)

        # ---------------------------------------------------------------- the repair
        self.sec("The repair")
        swb = pill("before the lock-down", GOLD, 26).move_to([0, 2.65, 0]); swa = pill("after the lock-down: settings frozen", TEAL, 26).move_to([0, 2.65, 0])
        ys = (1.45, .45, -.55)
        cp = [pill(c, MUTED, 22) for c in ("another chip", "helper data changed by one bit", "an offset moved by half a step")]
        for p, y in zip(cp, ys): p.move_to([-6.6+p.width/2, y, 0])
        rbf = [T(s, 22, CORAL).move_to([-1.5, y, 0], LEFT) for s, y in zip(("``reading does not fit'', misfit 0.080", "``key check failed'', misfit 0.003", "the misfit changes: the host learns"), ys)]
        ar2 = lambda a, b: Arrow(a, b, buff=.08, color=MUTED, stroke_width=3, tip_length=.2)
        ab = VGroup(*[ar2(p.get_right(), [-1.6, y, 0]) for p, y in zip(cp, ys)])
        one = box(col(T(r"\textbf{key check failed}", 28, TEAL), T("misfit: not shown", 24), T("same number of steps", 24), buff=.28, edge=ORIGIN), TEAL, buff=.35).move_to([3.6, .45, 0])
        aa = VGroup(*[ar2(p.get_right(), one.get_left()+UP*(y-.45)*.4) for p, y in zip(cp, ys)])
        fuse = card("Before the lock-down", "the host sees the misfit, because production needs it; this host must be trusted. A product must close this for ever with a fuse: none is designed.", w=11.5, color=CORAL, hs=24, bs=24).move_to([0, -2.55, 0])
        self.beat("The repair. Once the settings are frozen by the lock-down, the chip tells less. | A reading that does not fit is reported like a failed check: one error for all causes. | "
                  "The misfit is shown only if a key was made. | And the run takes the same steps either way.",
                  [swb, *cp, ab, *rbf], [ReplacementTransform(swb, swa), FadeOut(ab), *[FadeOut(m) for m in rbf], aa, one[0], one[1][0]], one[1][1], one[1][2])
        self.beat("Before the lock-down the host still sees the misfit, because production needs it, and that host must be trusted. A product must shut this door with a fuse, and no fuse is designed.", fuse)

        # ---------------------------------------------------------------- what may be claimed
        self.sec("What may be claimed")
        top = T("a device key is judged by three questions", 26, MUTED).move_to([1.8, 2.9, 0])
        q = VGroup(card("1. Different in every chip?", "At most 206 bits per cavity (walls rough by 1 nm, shape off by 5 nm, both assumed). Our code keeps about 53. Four cavities reach 128 bits if their shape errors are independent, with little reserve.", w=3.7, color=GOLD, hs=24, bs=22),
                   card("2. Does it repeat?", "In simulation, yes: if the cavity is held at one temperature and the laser within about 3 GHz of it. Not otherwise.", w=3.7, color=TEAL, hs=24, bs=22),
                   card("3. Can it be learned?", "Yes, by whoever sees the raw outputs for six inputs: the cavity is linear. So it is a device key only, not a circuit that answers public challenges with raw readings.", w=3.7, color=CORAL, hs=24, bs=22)).arrange(RIGHT, buff=.3, aligned_edge=UP).move_to([0, .35, 0])
        hp = T("Helper data are public. They cost secret bits; the numbers allow for one enrolment.", 22, MUTED).move_to([0, -3.3, 0]); vy = -2.0
        b0 = Rectangle(width=3.8, height=.3, stroke_color=MUTED, stroke_width=1.5).move_to([q[0].get_x(), vy, 0]); b1 = Rectangle(width=3.8*53/206, height=.3, stroke_width=0, fill_color=GOLD, fill_opacity=1).move_to(b0.get_left(), LEFT)
        v1 = VGroup(b0, b1, T("per cavity: about 53 kept of at most 206 bits", 20, GOLD).move_to([q[0].get_x(), vy-.45, 0]))
        v2 = VGroup(row(pill("oven", CORAL, 20), pill("laser lock", VIO, 20), buff=.3).move_to([q[1].get_x(), vy, 0]), T("both are needed", 20, TEAL).move_to([q[1].get_x(), vy-.45, 0]))
        ch = row(pill("6 inputs", MUTED, 20), pill("matrix", MUTED, 20), pill("key", CORAL, 20), buff=.45).move_to([q[2].get_x(), vy, 0])
        v3 = VGroup(ch, arrow(ch[0].get_right(), ch[1].get_left()), arrow(ch[1].get_right(), ch[2].get_left()), T("raw readings must stay inside", 20, CORAL).move_to([q[2].get_x(), vy-.45, 0]))
        self.beat("A device key is judged by three questions. | "
                  "Is it different in every chip? A cavity holds at most two hundred and six secret bits, with assumed errors, and our code keeps about fifty three. "
                  "Four cavities reach a hundred and twenty eight bits if their shape errors are independent, with little reserve. | "
                  "Does it repeat? In simulation, yes, if the cavity is held at one temperature and the laser within about three gigahertz. | "
                  "Can it be learned? Yes, by whoever sees the raw outputs for six inputs, because the cavity is linear. So this is a device key only, not a circuit that answers public challenges.",
                  top, [RT(3, late(q[0], 0, .4), late(v1, .5, 1))], [RT(3, late(q[1], 0, .4), late(v2, .5, 1))], [RT(6, late(q[2], 0, .2), late(v3, .3, .5), late(hp, .8, 1))])

        # ---------------------------------------------------------------- comparison
        self.sec("Against keys from electronic circuits")
        AX0, AX1 = -3.3, 4.7; ex = lambda v: AX0+(math.log10(v)+15)*(AX1-AX0)/12; tx_ = lambda v: AX0+math.log10(v)*(AX1-AX0)/2
        EN = [("14 nm CMOS, measured", 4e-15, "4 fJ", BLUE_), ("65 nm CMOS, measured", 1.5e-14, "15 fJ", BLUE_), ("22 nm CMOS, measured", 1.9e-13, "0.19 pJ", BLUE_), ("this design, simulated", .037/128, "37 mJ for 128 bits", GOLD)]
        TM = [("ring oscillators, FPGA", 5.6, "5.6 ms", BLUE_), ("this design, simulated", 27.4, "27.4 ms", GOLD)]
        def bars_(D, f, y0):
            nm, br, vl = [], [], []
            for i, (n, v, s, c) in enumerate(D):
                y = y0-.5*i; b = Rectangle(width=f(v)-AX0, height=.3, stroke_width=0, fill_color=c, fill_opacity=1).move_to([(f(v)+AX0)/2, y, 0])
                nm.append(T(n, 22, c).move_to([AX0-.25, y, 0], RIGHT)); br.append(b); vl.append(T(s, 20, c).next_to(b, RIGHT, .12))
            return nm, br, vl
        def axis_(y, f, ticks): return VGroup(Line([AX0, y, 0], [AX1, y, 0], color=MUTED, stroke_width=2), *[VGroup(Line([f(v), y, 0], [f(v), y-.1, 0], color=MUTED, stroke_width=2), T(s, 20, MUTED).move_to([f(v), y-.3, 0])) for v, s in ticks])
        en_, eb, ev = bars_(EN, ex, 2.45); tn, tb_, tv = bars_(TM, tx_, -.85)
        ea = axis_(.65, ex, ((1e-15, "1 fJ"), (1e-12, "1 pJ"), (1e-9, "1 nJ"), (1e-6, r"1 $\mu$J"), (1e-3, "1 mJ"))); ta_ = axis_(-1.65, tx_, ((1, "1 ms"), (10, "10 ms"), (100, "100 ms")))
        e_t = T(r"\textbf{energy for each bit}", 24, GOLD).move_to([-6.7, 2.95, 0], LEFT); t_t = T(r"\textbf{time for a key of 128 bits}", 24, GOLD).move_to([-6.7, -.35, 0], LEFT)
        sn = T("logarithmic scales; the others per raw bit, ours per key bit", 20, MUTED).move_to([6.7, 2.95, 0], RIGHT)
        los = T("As a key alone, the photonic chip loses on every count in the table.", 28, CORAL).move_to([0, -2.75, 0]); plus = T("and it needs a laser, four ovens and a second chip", 22, MUTED).move_to([0, -3.3, 0])
        gr = lambda b: GrowFromEdge(b, LEFT)
        self.beat("Keys from the variations of transistors are in products, and their figures are measured. | They need femtojoules to picojoules for each raw bit. | "
                  "Our simulated chip needs thirty seven millijoules for a hundred and twenty eight bits. Each mark on this scale is a factor of a thousand. | "
                  "A key from ring oscillators takes five point six milliseconds. Ours takes twenty seven point four, with a laser, four ovens and a second chip. | "
                  "As a key alone, the photonic chip loses on every count in the table.",
                  [e_t, ea, sn, *en_[:3]], [RT(2.0, *[gr(b) for b in eb[:3]], *[late(v, .6, 1) for v in ev[:3]])], [RT(4.5, GrowFromEdge(eb[3], LEFT, rate_func=squish_rate_func(smooth, .1, .8)), late(en_[3], 0, .1), late(ev[3], .8, 1))],
                  [RT(3.5, late(VGroup(t_t, ta_, *tn), 0, .25), GrowFromEdge(tb_[0], LEFT, rate_func=squish_rate_func(smooth, .25, .5)), late(tv[0], .5, .6), GrowFromEdge(tb_[1], LEFT, rate_func=squish_rate_func(smooth, .6, .9)), late(tv[1], .9, 1))],
                  [los, late(plus, .5, 1)])
        self.wipe()
        th = T("Three things could speak for it", 32).move_to([-2.6, 2.6, 0]); stamp = box(T(r"\textbf{none of them shown}", 26, CORAL), CORAL, buff=.2).move_to([4.2, 2.6, 0])
        f3 = VGroup(card("It identifies the photonic chip itself", "where a product already contains a photonic chip with a laser, as optical links do", w=3.7, color=BLUE_, hs=23, bs=22),
                    card("No cells that hold a state", "the secret is the shape of walls; the light that carries it is gone in a picosecond", w=3.7, color=BLUE_, hs=23, bs=22),
                    card("The same receivers give random bits", "from shot noise; the control chip delivers 2.6 Mbit/s in simulation", w=3.7, color=BLUE_, hs=23, bs=22)).arrange(RIGHT, buff=.3, aligned_edge=UP).move_to([0, .1, 0])
        self.beat("Three things could speak for it, and we have shown none of them. | It identifies the photonic chip itself. | "
                  "The secret is not held in cells that have a state. | And the same receivers give random bits.",
                  [th, late(stamp, .5, 1)], f3[0], f3[1], f3[2])

        # ---------------------------------------------------------------- not done
        self.sec("What is not done")
        im = image("billiard_key_package.png", 4.5).move_to([-4.2, .45, 0]); pr_ = T(r"\textbf{PROPOSED} package: no chip exists", 24, CORAL).next_to(im, DOWN, .25)
        fr_ = Rectangle(width=im.width+.1, height=im.height+.1, stroke_color=CORAL, stroke_width=3).move_to(im)
        ND = ["a chip, and a process to make it", "measured statistics of real walls", "the whole cavity in three dimensions", "a laser at 940 nm with the needed stability", "a fuse",
              "masking against electrical side channels", "converters and heater drivers", "place and route of the control chip"]
        nd = col(*[VGroup(Square(.26, stroke_color=CORAL, stroke_width=2.5), T(s, 26)).arrange(RIGHT, buff=.28) for s in ND], buff=.3).move_to([3.0, .35, 0])
        self.beat("And much is not done. There is no chip and no process. There are no measured statistics of real walls. The whole cavity has not been simulated in three dimensions. | "
                  "The laser with the needed stability, a fuse, masking against electrical side channels, converters and heater drivers, place and route: all open. | "
                  "And the package shown in this film is a proposal.",
                  [RT(6, LaggedStart(*[FadeIn(m, shift=RIGHT*.2) for m in nd[:3]], lag_ratio=.8, rate_func=squish_rate_func(smooth, .15, .9))), late(im, 0, .15)],
                  [RT(8, LaggedStart(*[FadeIn(m, shift=RIGHT*.2) for m in nd[3:]], lag_ratio=.8))], [pr_, Create(fr_)])

        # ---------------------------------------------------------------- closing of the film
        self.closing("This closes the film. A ball in a hexagon meets the disc on every path, once the radius is three quarters of the side. The billiard mixes well, but it keeps no secret. | "
                     "So the chip puts the secret into the walls of a cavity: at most two hundred and six bits each, about fifty three kept, four cavities for one key. | "
                     "The key repeats only with an oven and a locked laser, and stays secret only if raw readings never leave the chip. All of this is design and simulation. | "
                     "The next steps are measurements on real walls, of their roughness and shape, that no simulation replaces.",
                     "A disc of at least three quarters of the side: every ray meets it. The billiard mixes well and keeps no secret.",
                     "The secret is in the walls: at most 206 bits per cavity (assumed errors), about 53 kept, four cavities for a key of 128 bits.",
                     "The key repeats only with an oven and a locked laser, and stays secret only if raw readings never leave the chip. All of it is simulation.",
                     "The next steps are measurements on real walls, of roughness and shape, that no simulation replaces.")
