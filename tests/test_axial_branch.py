import math
import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.axial_branch import check
from benchmarks.axial_defect import FMAX, H


class Branch(unittest.TestCase):
    def test_image_transform(self):
        # Include appreciable reflections in the slow norm as well as the
        # rapidly decaying norm used for existence. x² = rate * age.
        for rate in (.025, 1., 10000.):
            def images(x):
                return math.exp(-x*x)*(1+2*sum(
                    math.exp(-40*rate*j*j/(x*x)) for j in range(1, 81)))
            direct = 2*quad(images, 0., 8., epsabs=1e-13, epsrel=1e-13)[0]/math.sqrt(math.pi*1e7*rate)
            self.assertAlmostEqual(check(rate)["tip_factor"]/(4000+100*FMAX),
                                   direct, delta=1e-15)

    def test_branch(self):
        r = check()
        self.assertTrue(r["sufficient"])
        self.assertLess(r["physical_max_K"], 321)
        self.assertLess(r["flux_factor"], .8)
        self.assertAlmostEqual(r["static_factor"],
                               400*321*2e-7/np.linalg.eigvalsh(H)[0])
        self.assertFalse(check(10.)["sufficient"])
        for rate in (-1., 0., np.inf):
            with self.assertRaises(ValueError):
                check(rate)
