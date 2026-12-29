import unittest
import numpy as np

from benchmarks.ritz_cycle import ritz, exact, tetra


class MirrorReference(unittest.TestCase):
    def test_affine(self):
        # Uniform free strain. Constraining y on the x edge puts all
        # xy shear into du_x/dy. The optical path doubles and reverses it.
        for dt in (-7,10):
            shear = 2*.8*.6*(15*dt+.2*dt**2)
            self.assertAlmostEqual(ritz(3,lambda x: x*0+300+dt),-2*shear,places=9)

    def test_ramp(self):
        temp = lambda x: exact("ramp",fraction=x)
        ref = ritz(8,temp)
        self.assertAlmostEqual(ref,ritz(8,temp,32,2),delta=.0001)
        coarse, fine = tetra(1,"ramp"), tetra(2,"ramp")
        for key in ("interpolated_y_ppm","sampled_y_ppm","coupled_y_ppm"):
            self.assertLess(abs(fine[key]-ref),abs(coarse[key]-ref))
        self.assertLess(abs(fine["sampled_y_ppm"]-ref),.6)
