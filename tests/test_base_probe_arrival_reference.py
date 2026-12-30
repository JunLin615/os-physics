import unittest

import numpy as np

from benchmarks.base_probe_arrival_reference import bounds, study
from benchmarks.base_probe_arrival_patch import study as patch


class Reference(unittest.TestCase):
    def test_equal_strip_norms_and_guards(self):
        for tangent in (True, False):
            first, next_time, original, centred = bounds(1e-5, 1e-5, 1e-5, tangent)
            self.assertLess(first, .004714)
            self.assertGreater(next_time, .004735)
            np.testing.assert_allclose(original, centred, rtol=1e-14, atol=0.)
        for args in ((1e-5, .01, .003), (1e-5, .02, .001),
                     (1e-5, 0., .001), (1e-5, .01, .007), (.00095, .01, .001)):
            with self.assertRaises(ValueError):
                bounds(*args, False)

    def test_tent_density_and_gradient_norms(self):
        r, y, z = .00001, .01, .001
        first, _, _, centred = bounds(r, y, z, True)
        _, _, axial, _ = bounds(r, y, z, False)
        w = np.sqrt((2/(3*r)+2/(3*y))*(1/(2*r)+1/(2*z)))
        d = np.sqrt((2/r**3+2/y**3)*(1/(2*r)+1/(2*z)))
        theta = np.linspace(0, np.pi/2, 10001)
        h = .0047141-first
        factor = np.cos(theta)*(2/np.sqrt(640)+np.sin(theta)*d*h/(2*w))
        self.assertAlmostEqual(centred[0]/axial[0], w*r*np.sqrt(factor.max()/(2/40)), places=7)

    def test_reference_replacement_preserves_original_reading(self):
        out = study(2, 2, 4, tangent=True)
        np.testing.assert_allclose(out["original_m"], patch(2, 2, 4, tangent=True)["volume_m"],
                                   atol=1e-18)
        self.assertLess(out["centred_upper_m"][0], .51*out["original_upper_m"][0])
        self.assertGreater(abs(out["first_minus_second_m"][0]), 1e-15)
