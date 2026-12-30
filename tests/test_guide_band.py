import unittest

import numpy as np

from benchmarks.guide_band import response, study


class Band(unittest.TestCase):
    def test_symmetry_and_uniform_mode(self):
        response_matrix = response(3, 5e14, "upper", -.25e-9)[:, 1:]
        np.testing.assert_allclose(response_matrix, response_matrix.T, atol=1e-22)
        for guide in (5.e12, 5.e14):
            result = study(degree=2, guide=guide, skew_nm=0., load_N=0., face_order=4, time_order=2)
            pressure = 1.5e-9/(1/5e12+.36*.02/70e9+.64/guide)
            self.assertAlmostEqual(result["impulse_N_s"], 4/3*.25*pressure*1e-4)
            np.testing.assert_allclose(result["offset_m"], 0., atol=1.e-15)

    def test_iteration_residual(self):
        for band, sign in (("lower", -1.), ("upper", 1.)):
            a, b = [study(4, band=band, iterations=n, face_order=8, time_order=10) for n in (4, 64)]
            self.assertLess(abs(a["impulse_N_s"]-b["impulse_N_s"]), a["iteration_error_N_s"])
            for p, q, radius in zip(a["centered_moments_N_m_s"], b["centered_moments_N_m_s"],
                                     a["iteration_moment_error_N_m_s"]):
                self.assertLess(abs(p-q), radius)
            self.assertGreater(sign*b["offset_m"][1], 0.)

    def test_inputs(self):
        for bad in (dict(guide=0.), dict(band="middle"), dict(face_order=3)):
            with self.assertRaises(ValueError):
                study(**bad)
