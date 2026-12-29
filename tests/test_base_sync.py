import unittest

import numpy as np

from benchmarks.base_gauges import request
from benchmarks.base_sync import compare, filtered_modes


class SynchronizedClocks(unittest.TestCase):
    def test_ramp_at_triple_pole(self):
        # One free vertex, force along x. The second ramp starts at .02 s.
        omega = np.sqrt(4000.)
        samples = np.array([.05, .02, .011, .02, 0.])
        weights = np.zeros(12)
        weights[9] = 1.
        result = filtered_modes(request()["structure"], [0., .02, .05],
                                [[0., 0., 0.], [1., 0., 0.], [-.5, 0., 0.]],
                                samples, 2*omega, weights, 1/omega)

        def ramp(t):
            z = omega*np.maximum(t, 0.)
            return -2.5/omega**3*(z-3+(3+2*z+.5*z*z)*np.exp(-z))

        np.testing.assert_allclose(result, 50*ramp(samples)-100*ramp(samples-.02),
                                   atol=2e-15, rtol=0.)

    def test_clock_and_mesh(self):
        result = compare((1, 2))
        np.testing.assert_allclose(np.array(result["rates_ppm"]) @ np.diff(result["cuts_s"]),
                                   0., atol=1e-13)
        t = np.array(result["samples_s"])
        np.testing.assert_allclose(t[2:]-t[1], [[11e-6, -5e-6], [-11e-6, 5e-6]], atol=1e-17)
        coarse, fine = result["rows"]
        for row in (coarse, fine):
            np.testing.assert_allclose(row["dop853_rad"], row["modes_rad"], rtol=0., atol=1e-13)
            self.assertLess(row["drift_change_rad"][0], 0.)
            self.assertGreater(row["drift_change_rad"][1], 0.)
        np.testing.assert_allclose(coarse["mesh_drift_interaction_rad"],
                                   np.subtract(coarse["drift_change_rad"], fine["drift_change_rad"]))
        self.assertGreater(abs(coarse["mesh_drift_interaction_rad"][0]), 5e-9)

    def test_invalid(self):
        for kw in (dict(ppm=1e6), dict(offset_s=-.01), dict(divisions=(2, 1))):
            with self.assertRaises(ValueError):
                compare(**kw)
