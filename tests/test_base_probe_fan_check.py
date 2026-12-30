import unittest

from benchmarks.base_probe_fan_check import study
from benchmarks.base_probe_fan_relax import both


class FanChecks(unittest.TestCase):
    def test_gauss_vs_rational(self):
        result = study(2, 2)
        self.assertEqual(result["generators"], 48)
        for axis, (_, work) in zip("yz", both(2, 2), strict=True):
            self.assertAlmostEqual(result["estimated_m_N"][axis], float(work), places=13)
        with self.assertRaises(ValueError):
            study(0)
