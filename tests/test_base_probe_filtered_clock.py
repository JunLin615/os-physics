from fractions import Fraction as Q
import unittest

from benchmarks.base_probe_continuum_clock import study as raw
from benchmarks.base_probe_filtered_clock import lag_bound, study
from benchmarks.base_probe_tiles import solve


class FilteredClock(unittest.TestCase):
    def test_constant_direction_preserves_area_including_tail(self):
        pieces = [(1, (3, 4), (3, 4)), (2, (0, 0), (3, 4))]
        for n in (1, 8, 32):
            bound, residual = lag_bound(pieces, Q(1, 2), n)
            self.assertGreaterEqual(bound, 10)
            self.assertLessEqual(bound-10, 2*residual+Q(1, 10**16))

    def test_tiling_and_filter_contract(self):
        result = study(2, 3)
        self.assertEqual(result["compliance_m_N"], solve(2, 3)["upper_m_N"])
        for filtered, baseline in zip(result["rows"], raw(3)["rows"], strict=True):
            self.assertLess(Q(filtered["common_m_s2"]), Q(baseline["common_m_s2"]))
            self.assertLess(Q(filtered["opposite_m_s2"]), Q(baseline["opposite_m_s2"]))
            self.assertLess(Q(filtered["bound_m"]), Q(baseline["bound_m"]))
            self.assertGreater(Q(filtered["bound_m"]), Q(1, 10**8))

    def test_width_and_zero(self):
        self.assertEqual(study(1, 2, 0, 2)["rows"][1]["bound_m"], "0")
        with self.assertRaises(ValueError):
            study(1, 2, Q(7, 2000), 2)
        with self.assertRaises(ValueError):
            lag_bound([], Q(0), 1)
