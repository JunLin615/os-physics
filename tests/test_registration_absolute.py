import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import csr_matrix, diags

from benchmarks.registration_absolute import audit, gates, match


class AbsoluteClocks(unittest.TestCase):
    def test_clock_order_and_lag(self):
        pairs = gates([10, 80], [2, 6], -1)*1.e6
        np.testing.assert_allclose(pairs, [[[9, 11], [8, 10]], [[79, 81], [78, 80]],
                                           [[7, 13], [6, 12]], [[77, 83], [76, 82]]])
        for args in (([2], [5], 0), ([2], [2], -2), ([2], [0], 0), ([2], [1], np.nan)):
            with self.assertRaises(ValueError):
                gates(*args)
        with self.assertRaises(ValueError):
            audit(steps=[64, 64])

    def test_nonproportional_dissipation(self):
        # Lowest generalized eigenpair is (4, [1,1]); damping mixes modes.
        mass = diags([2., 1.])
        stiffness = csr_matrix([[9., -1.], [-1., 5.]])
        damping = diags([1., 5.])
        alpha, frequency = match(mass, stiffness, damping)
        self.assertAlmostEqual(alpha, 6/3)
        self.assertAlmostEqual(frequency, 1/np.pi)

    def test_full_span_projection_and_factorial_sum(self):
        # One eigenvector plus two static directions span this synthetic model.
        # Time and exposure checks use SDIRK/Hermite vs augmented exponentials.
        def system(model, xyz):
            x, y, z = xyz
            k = diags([1., 2., 3.])*1.e8
            load = np.array([[1., 1.], [x*z, 0.], [0., y]])*1.e8
            taps = np.array([[1., 1., 0.], [1., 0., 1.]])
            return diags(np.ones(3)), k, k*2.e-6, load, taps

        with patch("benchmarks.registration_absolute.operators", system):
            result = audit(modes=1, rates=[8192., 16384.], centers_us=[100.],
                           widths_us=[4.], steps=[128])
        values = result["projected_nrad"]
        effects = result["contrasts_nrad"]
        total = np.asarray(values["xyz"])-values["base"]
        np.testing.assert_allclose(sum(map(np.asarray, effects.values())), total, atol=1.e-10)
        np.testing.assert_allclose(np.array(effects["xz"])[1]-effects["xz"][0],
                                   result["mass_minus_solid_contrasts_nrad"]["xz"])
        diff = np.asarray(result["fine_full_minus_projected_nrad"]["128"])
        self.assertEqual(diff.shape, (2, 2, 1, 2))
        np.testing.assert_allclose(diff, 0., atol=1.e-5)
