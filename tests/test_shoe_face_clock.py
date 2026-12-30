import unittest

import numpy as np

from benchmarks.shoe_face_clock import background_matrix, integrate, dense_coupon


class WarmBath(unittest.TestCase):
    def test_uniform_flux(self):
        for n in (1, 2, 3):
            B = background_matrix(n, 4000.)
            self.assertAlmostEqual(B.sum(), .4)
            np.testing.assert_array_equal(B, B.T)
            self.assertEqual(np.count_nonzero(B.sum(axis=0)), (n+1)**2)
        with self.assertRaises(ValueError):
            background_matrix(2, -1.)

    def test_uniform_gap(self):
        mechanics, *_ = dense_coupon(nodal=True, divisions=2)
        for rise in (0., 3., 5.):
            self.assertAlmostEqual(mechanics(np.full(27, rise), return_gap=True),
                                   2e-6-4e-7*rise, places=14)

    def test_no_background(self):
        result = integrate(1, 0., max_step=.5)
        self.assertEqual(result["crossings_s"], [])
        self.assertEqual(result["inward_J"], 0.)
        self.assertEqual(result["end_force_N"], 0.)

    def test_partial_contact(self):
        result = integrate()
        self.assertAlmostEqual(result["crossings_s"][0], 1.69527266, places=6)
        self.assertAlmostEqual(result["end_force_N"], 16.54855, places=4)
        self.assertTrue(0 < result["end_area_m2"] < 1e-4)

    def test_continuum_before_contact(self):
        from benchmarks.shoe_free_bath import study, rise_bounds
        coarse, fine = study(3), study(12)
        self.assertTrue(coarse["end_contact_excluded"])
        self.assertGreater(coarse["onset_s"][0], 2.5)
        for key in ("onset_s", "free_gap_m", "free_mean_K"):
            self.assertLess(coarse[key][0], fine[key][0])
            self.assertGreater(coarse[key][1], fine[key][1])
        # Even the initial 8 W maintained for 2.5 s gives only 10 K.
        # In the small Biot limit the slope approaches h*20/(rho*c*L).
        expected = 20*1e-3*2.5/(1e6*.02)
        self.assertAlmostEqual(rise_bounds(2.5, background=.001)[1]/expected, 1., places=5)
        with self.assertRaises(ValueError):
            rise_bounds(-1.)
