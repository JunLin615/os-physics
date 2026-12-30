import math
import unittest

import numpy as np
from scipy.special import erf, roots_legendre

from benchmarks.shoe_strip_balance import compare as balance
from benchmarks.shoe_strip_depth import compare as depth
from benchmarks.shoe_strip_local import compare, _source


class StripLocal(unittest.TestCase):
    def test_face_mean(self):
        r = compare(32, width_m=.01)
        self.assertAlmostEqual(r["half_space_K"], 200*r["energy_J"]/math.sqrt(math.pi))
        f = depth(8, width_m=.01)
        self.assertAlmostEqual(f["strip_implicit_K"], f["implicit_K"], delta=1e-16)
        self.assertAlmostEqual(f["strip_continuous_K"], f["continuous_K"], delta=1e-16)

    def test_image_integral(self):
        # Time variable sqrt(age/duration). Reflect through y=0.
        # At y=.01 the next images are >90 diffusion lengths away.
        row = balance(2, 2)
        t, weights = roots_legendre(96)
        d = .0001*(t+1)
        mean = 0.
        for y, energy in _source(row, 32):
            fraction = .5*(erf((.001-y[:, None])/d)+erf((.001+y[:, None])/d))
            mean += energy @ fraction @ weights/2
        rise = mean*2*.0001/(math.sqrt(math.pi)*10*.001*.01*.001)
        modal = compare(256, 48)
        self.assertAlmostEqual(modal["half_space_K"], rise, delta=5e-9)
        self.assertLess(abs(modal["load_difference_J"]), 2e-15)
        self.assertTrue(modal["pair_exceeded"])
        self.assertGreater(modal["implicit_K"], 2*depth(16, tensor_mass=True)["strip_implicit_K"])
