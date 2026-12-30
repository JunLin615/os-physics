import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_band import scan


class FixtureBand(unittest.TestCase):
    field = dict(tangent_free=csr_matrix([[100.]]), bulk_free=csr_matrix([[75.]]),
                 mass_free=csr_matrix([[1.]]))

    def test_displacement_resonance(self):
        r = scan(self.field, [1.], [1., 1.5, 2.], .5, .02)
        # Damping c = .5 + .02*75 = 2, peak at sqrt(k-c²/2).
        peak, = r["extrema"]
        self.assertAlmostEqual(peak["frequency_Hz"], np.sqrt(98.)/(2*np.pi), places=6)
        self.assertAlmostEqual(peak["magnitude_m_N"], 1/np.sqrt(396.))
        self.assertEqual(peak, r["largest_candidate"])
        self.assertGreater(r["samples"][0]["squared_slope_m2_N2_Hz"], 0.)
        self.assertLess(r["samples"][-1]["squared_slope_m2_N2_Hz"], 0.)

    def test_boundary_and_sample_failure(self):
        r = scan(self.field, [1.], [2., 3.], 1., 0.)
        self.assertEqual(r["largest_candidate"]["frequency_Hz"], 2.)
        r = scan(self.field, [1.], [1., 10/(2*np.pi), 2.], 0., 0.)
        self.assertIn("unresolved", r["samples"][1])
        self.assertNotIn("largest_candidate", r)
        with self.assertRaises(ValueError):
            scan(self.field, [1.], [1., 1.], .1, .2)
