import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.base_rectangle import audit


class Rectangle(unittest.TestCase):
    def test_independent_convolution(self):
        row = audit()
        for point in (row["full"]["max"], row["full"]["min"],
                      dict(offset_s=.0007022, rate_ppm=-1999.99)):
            total = 0.
            for delay, tau, sign in ((0., .005, -1), (.001, .012, 1)):
                for nominal in (.01, .03, .05):
                    t = nominal+delay
                    end = t+point["offset_s"]+(t-.03)*point["rate_ppm"]*1e-6
                    for square in (4000., 12000.):
                        def kernel(s):
                            raw = -1.25*(1-np.cos(np.sqrt(square)*s))/square
                            return np.exp((s-end)/tau)*raw/tau
                        total += sign*quad(kernel, 0., end, epsabs=1e-15)[0]/3
            lo, hi = row["full"]["enclosure"]
            self.assertTrue(lo <= total <= hi)
            if "strain" in point:
                self.assertAlmostEqual(point["strain"], total, places=15)

    def test_dependency(self):
        out = audit()
        self.assertGreater(out["separate_sum"][1], out["upper_limit"])
        self.assertEqual(out["decision"], "within")
        self.assertEqual(audit(limit=62.4e-6)["decision"], "unresolved")
        self.assertEqual(audit(limit=62e-6)["decision"], "exceeds")
        self.assertAlmostEqual(out["full"]["bound"]/audit(panels=128)["full"]["bound"], 4)
        with self.assertRaises(ValueError):
            audit(offset_s=.01)
