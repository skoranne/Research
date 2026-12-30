from common import *
class S00(Talk):
    num, title, sub = 0, "Pipeline test", "rays, waves, plots, voice"
    def construct(self):
        self.opening("This is a test of the billiard video pipeline.")
        self.sec("Rays")
        tb = Table(a=2.5, r=0.76, c=LEFT*3.4+DOWN*.3); pts = trace(-0.2, -S3/2+1e-9, 1.2, 40, 0.76); o = tb.path(pts)
        t2 = Table(a=2.5, r=0.4, c=RIGHT*3.4+DOWN*.3); o2 = t2.orbit(-0.2, -S3/2+1e-9, 1.2, 40, color=TEAL)
        self.beat("A ray bounces in the hexagon with the large disc, | and in the table of the poster.", [tb, RT(6, Create(o, rate_func=linear))], [t2, RT(6, Create(o2, rate_func=linear))])
        self.sec("Waves")
        F = movie(); k = ValueTracker(1); im = always_redraw(lambda: fieldimg(F[int(k.get_value())], F[0], h=5.6).move_to(LEFT*3+DOWN*.3))
        d = dat("billiards_memory.dat"); g = graph(d["n"], [abs(v) for v in d["pb"]], logx=True, logy=True, xl="lag in wall collisions", yl="autocorrelation", xr=(1, 256), yr=(1e-5, 1)).move_to(RIGHT*3.5+DOWN*.2)
        g.add(curve(g, d["n"], [abs(v) for v in d["pa"]], CORAL))
        tab = grid([["Roughness", "limit", "kept"], ["1 nm", "206", "53"], ["2 nm", "286", "85"]]).move_to(RIGHT*3.5+UP*2.6)
        self.add(im)
        self.beat("Light enters at one port and fills the cavity. | The memory of the angle falls quickly.", RT(8, k.animate(rate_func=linear).set_value(len(F)-1)), [g, tab])
