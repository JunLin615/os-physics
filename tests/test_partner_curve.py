import unittest

import numpy as np

from benchmarks.shoe_partner_curve import stretch


class Stretch(unittest.TestCase):
    def test_work_convergence_and_fixed_slip(self):
        old = None
        for k in (1, 2, 4, 16):
            r = stretch(k)
            self.assertAlmostEqual(r["slip_m"], .13)
            np.testing.assert_allclose(r["shear_Pa"], [.4, 0.], atol=1e-14)
            self.assertGreater(r["difference_J_m2"], 0.)
            self.assertLess(r["difference_J_m2"], r["bound_J_m2"])
            if old is not None:
                self.assertLess(r["difference_J_m2"], old/3.8)
            old = r["difference_J_m2"]
