from common import *
class S00(Talk):
    num, title, sub = 0, "Pipeline test", "field map, chip, voice"
    def construct(self):
        self.opening("This is a test of the PRAMATRA video pipeline.")
        self.sec("A field map")
        im = fieldmap("field_link_1.bin", h=2.4).scale_to_fit_width(12.5)
        self.beat("Light enters one guide of the link tile, | and the couplers split it over four guides.", FadeIn(im), chip().scale(.6).to_edge(DOWN))
