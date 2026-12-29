import unittest

import numpy as np

from benchmarks.feedback_coherent import average


class UncertainPhase(unittest.TestCase):
    def test_tangent_and_wrap(self):
        # Mean = -1/2, total modulus = 1, radius 1/4. Both waves
        # may move by the same complex increment towards the tangent.
        m = np.array([.75, .25])
        a = np.array([-1., 1.])
        row = average(m, np.zeros(2), a, relative_error=.25)
        self.assertAlmostEqual(row["phase_half_width_rad"], np.pi/6)
        for sign in (-1, 1):
            perturbed = m @ (a+.25*np.exp(sign*1j*np.pi/3))
            self.assertAlmostEqual(abs(np.angle(perturbed/(-.5))), row["phase_half_width_rad"])

    def test_zero_possible(self):
        args = np.array([.75,.25]), np.zeros(2), np.array([-1.,1.])
        row = average(*args, relative_error=.5)
        self.assertIn("unresolved", row)
        self.assertNotIn("bench_phase_rad", row)
        self.assertNotIn("phase_half_width_rad", row)
        for value in (-.1, np.inf, np.nan):
            with self.assertRaises(ValueError):
                average(*args, relative_error=value)
