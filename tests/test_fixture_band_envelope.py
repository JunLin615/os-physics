import unittest

import numpy as np
from scipy.sparse import csr_matrix, diags

from benchmarks.fixture_band import scan
from benchmarks.fixture_band_envelope import envelope


class Envelope(unittest.TestCase):
    def test_hidden_peak_and_minimum(self):
        f = dict(mass_free=diags([1., 1.]), tangent_free=diags([100., 144.]),
                 bulk_free=diags([100., 144.]))
        args = f, [1., .5], [1.43, 1.88], .06, 0.
        missed = scan(*args)
        self.assertEqual(missed["extrema"], [])
        self.assertLess(missed["largest_candidate"]["magnitude_m_N"], .06)
        trial = envelope(*args, tolerance=.0001, budget=0)
        self.assertIn("unresolved", trial)
        self.assertGreater(trial["amplitude_m_N"][1], 1.66)

        r = envelope(*args, tolerance=.0001, budget=32)
        self.assertNotIn("unresolved", r)
        low, high = r["amplitude_m_N"]
        self.assertLessEqual(high-low, .0001)
        self.assertGreater(low, 1.66)
        w = np.linspace(1.43, 1.88, 200001)*2*np.pi
        h = abs(1/(100-w*w+.06j*w)+.25/(144-w*w+.06j*w))
        self.assertLessEqual(max(h), high)
        self.assertAlmostEqual(max(h), low, delta=.0001)
        peak = w[np.argmax(h)]/(2*np.pi)
        self.assertTrue(any(a <= peak <= b for a, b in
                            (cell["interval_Hz"] for cell in r["possible_maxima"])))

    def test_nonproportional_damping_and_invalid_band(self):
        field = dict(mass_free=csr_matrix([[2., .25], [.25, 1.]]),
                     tangent_free=csr_matrix([[10., -1.], [-1., 5.]]),
                     bulk_free=csr_matrix([[8., -1.], [-1., 4.]]))
        args = field, [1., .5], [.2, .4, .5], .2, .02
        reference = scan(*args)["largest_candidate"]["magnitude_m_N"]
        low, high = envelope(*args, tolerance=1.e-5, budget=48)["amplitude_m_N"]
        self.assertLessEqual(low, reference)
        self.assertLessEqual(reference, high)
        self.assertLessEqual(high-low, 1.e-5)
        for grid, alpha in [([0., 1.], .2), ([1., .2], .2), ([1., 2.], 0.)]:
            with self.assertRaises(ValueError):
                envelope(field, args[1], grid, alpha, .02, tolerance=0., budget=1)

    def test_singular_drag(self):
        field = dict.fromkeys(("mass_free", "tangent_free", "bulk_free"), diags([0., 1.]))
        r = envelope(field, [1., .5], [1., 2.], .2, 0., tolerance=0., budget=0)
        self.assertIn("unresolved", r)
        self.assertNotIn("amplitude_m_N", r)
