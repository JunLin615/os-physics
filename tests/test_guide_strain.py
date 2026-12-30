import unittest

import numpy as np

from os_physics import solve


class StrainEnvelope(unittest.TestCase):
    def setUp(self):
        self.h = dict(free_m=[2e-9]*3, load_N=[0.]*3, skew_m=[0.]*3)
        # k L/E = 1, so completing the square is sharp under full contact.
        self.case = dict(kind="stop_guide_path", length_m=.02, width_m=.01,
                         E_Pa=70.e9, stiffness_N_m3=3.5e12, normal=[1, 0, 0],
                         times_s=[0., .5, 2.], histories=[self.h], degree=3, pixels=4, panels=2)

    def test_uniform_axial_exact_extremes(self):
        out = solve(dict(self.case, axial_strain_error_rms=[4e-8]*2))
        np.testing.assert_allclose(out["strain_impulse_error_N_s"], [.07, .21])
        np.testing.assert_allclose(out["impulse_N_s"], [.42, .98], rtol=1e-6)
        for sign in (-1, 1):
            h = dict(self.h, free_m=[2e-9+sign*.02*4e-8]*3)
            check = solve(dict(self.case, histories=[h]))
            self.assertAlmostEqual(np.mean(check["impulse_N_s"]), out["impulse_N_s"][int(sign > 0)])

    def test_material_corner_and_local_error(self):
        case = dict(self.case, axial_strain_error_rms=[0., 1e-6], elastic_range={"nu": [-.8, .3]},
                    stiffness_range_N_m3=[3.4e12, 4e12])
        out = solve(case)
        self.assertIsNone(out["offset_m"])
        self.assertEqual(out["intervals"][0], solve(dict(case, axial_strain_error_rms=None))["intervals"][0])
        expected = .5e-4*1.5e-6*np.sqrt(4e12*70e9*1.8/(.2*2.6)*.02)
        self.assertAlmostEqual(out["strain_impulse_error_N_s"][1], expected)

    def test_invalid_rms(self):
        for bad in ([0.], [-1., 0.], [0., np.nan], [True, False]):
            with self.assertRaises(ValueError):
                solve(dict(self.case, axial_strain_error_rms=bad))
