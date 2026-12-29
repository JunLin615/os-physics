import importlib.util
import unittest

import numpy as np

from benchmarks.pulse_audit import audit, continuous, setup


class PulseAudit(unittest.TestCase):
    def test_spring_mass_and_exposure_primitive(self):
        # Unit mass u''=k(q-u), sinusoidal support acceleration q''.
        w, k = 2*np.pi, 16.
        mat = np.zeros((8, 8))
        mat[0, 1] = 1.
        mat[1, :3] = [-k, 0., k]
        mat[2, 4] = mat[3, 5] = mat[6, 0] = 1.
        t = np.array([.05, .25, .4, .91, 1.])
        state = continuous(mat, t)
        expected = t/w-(k*np.sin(w*t)/w**2-w*np.sin(4*t)/4)/(k-w*w)
        primitive = .5*t**2/w-(k*(1-np.cos(w*t))/w**3-w*(1-np.cos(4*t))/k)/(k-w*w)
        np.testing.assert_allclose(state[:, 0], expected, atol=1.e-14)
        np.testing.assert_allclose(state[:, 6], primitive, atol=1.e-14)
        delayed = np.maximum(t-.125, 0.)
        np.testing.assert_allclose(state[:, 3], .5*(delayed/w-np.sin(w*delayed)/w**2))
        # First 1/4 cycle under linearly interpolated support acceleration.
        np.testing.assert_allclose(continuous(mat, t[:2], 8)[:, 2], 4*t[:2]**3/6)

    def test_fixed_drive_refinement(self):
        coarse, fine = [audit(32, count, 12) for count in (64, 128)]
        for result in (coarse, fine):
            total = sum(result[k] for k in ("sine_reference_rad", "input_error_rad",
                        "exposure_error_rad", "integration_error_rad", "reduction_difference_rad"))
            self.assertAlmostEqual(total, result["reading_rad"], delta=1.e-18)
            self.assertLess(abs(result["reduction_difference_rad"]), 1.e-12)
        self.assertAlmostEqual(coarse["input_error_rad"], fine["input_error_rad"], delta=1.e-16)
        for source in ("integration_error_rad", "exposure_error_rad"):
            self.assertTrue(3.7 < coarse[source]/fine[source] < 4.3)
        self.assertAlmostEqual(fine["reading_rad"]*1.e9, 122.17068, delta=.001)

    def test_reject_off_grid(self):
        for args in [(32, 48), (32, 64, 2.), (32, 64, .5, .001)]:
            with self.assertRaises(ValueError):
                setup(*args)

    @unittest.skipUnless(importlib.util.find_spec("skfem"), "optional scikit-fem")
    def test_hex_full_and_reduced_response(self):
        from benchmarks.pulse_spatial import compare
        out = compare(1, samples=32, steps=64, modes=12)
        for row in (out["p2"], out["q2"]):
            near, far = row["sine_means_m"]
            self.assertAlmostEqual(np.arctan2(near-far, .075), row["sine_reference_rad"], delta=1.e-18)
            total = sum(row[k] for k in ("sine_reference_rad", "input_error_rad",
                        "exposure_error_rad", "integration_error_rad", "reduction_difference_rad"))
            self.assertAlmostEqual(total, row["reading_rad"], delta=1.e-18)
            self.assertLess(abs(row["reduction_difference_rad"]), 1.e-12)
        self.assertAlmostEqual(out["p2_minus_q2_sine_rad"]*1.e9, -10.408, delta=.002)
