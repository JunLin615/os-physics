import unittest

import numpy as np

from benchmarks.base_probe_ritz import assemble, study, trace


class Ritz(unittest.TestCase):
    def test_linear_displacements(self):
        mass, stiffness, load = assemble(2)
        # x = 0.1 (P0+P1), constant over each section.
        u = .1*np.eye(len(mass))[::len(mass)//3][:3]
        np.testing.assert_allclose(u @ mass @ u.T, 2.4*.2**2/3*np.eye(3), atol=1e-14)
        np.testing.assert_allclose(u @ load, 2.4*.1*np.eye(3), atol=1e-14)
        np.testing.assert_allclose(u @ stiffness @ u.T, 480000*.002*np.diag([3, 1, 1]),
                                   atol=1e-10)

    def test_weighted_trace(self):
        values, coverage = trace(3, .08, .1, .08, .12, 1.)
        self.assertAlmostEqual(coverage, .25)
        self.assertAlmostEqual(values[0], 1.)
        self.assertAlmostEqual(values[1], 20*(.08+.02*2/3)-1)
        with self.assertRaises(ValueError):
            study(2, bounds=(.12, .13, .01, .02))
        with self.assertRaises(ValueError):
            study(2, slopes=(0., 1.01))

    def test_repeat_and_refine(self):
        coarse, fine = [study(p, counts=[1, 9, 3*(2*p)*(p+1)**2]) for p in (2, 3)]
        self.assertLess(fine["first_Hz"], coarse["first_Hz"])
        self.assertAlmostEqual(fine["predicted_m"][1]*1e6, -72.204788, places=4)
        for row in (coarse, fine):
            split, reduced, full = row["trials"]
            self.assertIn("splits", split["unresolved"])
            self.assertLess(reduced["reduced_minus_full_m"][1], -2e-9)
            np.testing.assert_allclose(full["reduced_minus_full_m"], [0., 0.], atol=1e-16)
