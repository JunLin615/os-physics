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
