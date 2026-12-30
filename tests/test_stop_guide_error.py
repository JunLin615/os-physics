import unittest
import numpy as np

from benchmarks.stop_line import study
from benchmarks.stop_line_time import history
from os_physics import solve


class GuideError(unittest.TestCase):
    case = dict(kind="stop_chord", nodes_m=[[0, 0, 0], [1, 0, 0], [0, 1, 0]], faces=[[0, 1, 2]],
                penetration_m=[[1]*3]*2, times_s=[0., 1.], residual_compliance_J=[0., 0.],
                stiffness_N_m3=2.)

    def test_signed_translation(self):
        # With positive uniform detached change the impulse cannot decrease.
        # A rigid driven platen attains the upper end.
        out = solve(dict(self.case, change_range=[.5, 2.], detached_change_m=[1]*3))
        np.testing.assert_allclose(out["impulse_N_s"], [1., 3.])
        self.assertEqual(out["impulse_error_N_s"], 2.)
        self.assertEqual(out["nominal_impulse_error_N_s"], 0.)

    def test_pure_moment(self):
        # Rigid platen p/k = 1 + a*(x - 1/3), a in [-1,1].
        # Mean (x-1/3)^2 = 1/18, and both extrema are attained.
        out = solve(dict(self.case, change_range=[-1., 1.], detached_change_m=[-1/3, 2/3, -1/3]))
        np.testing.assert_allclose(out["centered_first_moment_N_m_s"][0], [-1/18, 1/18])

    def test_skewed_guide(self):
        data = history(layers=2, panels=16, skew_error_nm=.02)
        # The detached trace includes axial warping, even at mid-height.
        self.assertGreater(abs(data["detached_change_m"][2]), 1.e-13)
        lo, hi = solve(data)["impulse_center_m"][2]
        for skew in (-.23, -.25, -.27):
            z = study(layers=2, skew_nm=skew, order=8)["center_m"][2]
            self.assertLess(lo, z)
            self.assertGreater(hi, z)

    def test_errors(self):
        for factors in (None, [1., -1.], [0., float("nan")]):
            with self.assertRaises(ValueError):
                solve(dict(self.case, detached_change_m=[1]*3, change_range=factors))
