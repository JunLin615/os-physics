from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_continuum_clock import change, pulse, sqrt_up, study
from benchmarks.base_probe_sparse_patch import acceleration_drive, case


class ContinuumClock(unittest.TestCase):
    def test_drive_calibration(self):
        data = case([2, 1, 1], "")
        drive = acceleration_drive(data["times_s"], data["acceleration_logs"], 3)
        for t, a in zip(drive["times_s"], drive["support_m_s2"]):
            x, z = pulse(Q(round(t*1000), 1000))
            np.testing.assert_allclose([float(x), 0., float(z)], a, atol=1e-15)
        self.assertEqual(pulse(Q(-1)), (0, 0))

    def test_outward_square_root(self):
        for x in (Q(0), Q(1, 10**60), Q(2), Q(1, 4)):
            self.assertGreaterEqual(sqrt_up(x)**2, x)
            if x:
                self.assertLess((sqrt_up(x)-Q(1, 10**18))**2, x)

    def test_zero_and_width_change(self):
        self.assertEqual(study(2, 0)["rows"][0]["bound_m"], "0")
        with self.assertRaises(ValueError):
            change(Q(7, 1000), Q(7, 2000))
        first, second = study(3)["rows"]
        self.assertGreater(Q(first["bound_m"]), Q(second["bound_m"]))
        self.assertGreater(Q(second["bound_m"]), Q(1, 10**8))
