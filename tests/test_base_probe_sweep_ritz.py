import unittest

import numpy as np

from benchmarks.base_probe_ritz import problem
from benchmarks.base_probe_sweep_ritz import endpoint, study
from benchmarks.base_sync import _propagate


class Rotated(unittest.TestCase):
    def test_log_and_full_oscillator_comparison(self):
        meta, square, start, force, times, decay, tau, modes = problem(
            2, (.01, .03, .07, .09), (1., 1.), return_modes=True)
        delta = endpoint(2, (1., 1.)) @ modes-start
        gates = np.array(meta["windows_s"]+[[.03, .04]])+np.array([-50.e-6, 50.e-6])[:, None, None]
        integral = _propagate(square, delta, force, times, gates.ravel(), decay, tau, False, integrate=True)
        actual = (np.diff(integral.reshape(gates.shape))/np.diff(gates))[:, :, 0]
        result = study(2)
        np.testing.assert_allclose(result["endpoint_samples_m"], actual, rtol=0., atol=1.e-16)
        self.assertLess(result["combined_m"][0][1], 0.)
        self.assertGreater(study(3)["combined_m"][0][0], 0.)

    def test_equivariance_with_fixed_and_rotated_density(self):
        for graded in (False, True):
            row = study(2, graded=graded)
            self.assertLess(max(row["rotation_defect_m"]), 1.e-15)
            if graded:
                self.assertLess(row["z_drive_m"][0][1], -3.e-9)
            else:
                self.assertLess(abs(np.asarray(row["z_drive_m"])).max(), 1.e-15)

    def test_reflection_blocks_match_full_motion(self):
        from benchmarks.base_probe_sweep_parity import study as split

        for p in (2, 3, 4):
            whole = study(p)
            reduced = split(p, cells=4)
            self.assertLess(reduced["count_x"]+reduced["count_z"], whole["count"])
            np.testing.assert_allclose(reduced["endpoint_samples_m"], whole["endpoint_samples_m"],
                                       atol=1.e-15, rtol=0.)

    def test_rational_grade_on_two_off_center_intervals(self):
        from fractions import Fraction
        from benchmarks.base_probe_sweep_parity import graded_mean

        for a, b in [(Fraction(-4, 5), Fraction(-2, 5)), (Fraction(2, 5), Fraction(4, 5))]:
            first = (a+2*b)/3
            second = a*a+4*a*(b-a)/3+(b-a)**2/2
            self.assertEqual(graded_mean(2, a, b), [1, first, (3*second-1)/2])
