import unittest

from benchmarks.drive_clock import model
from benchmarks.shutter import exposure
from os_physics import solve


class DriveClock(unittest.TestCase):
    def test_common_shift(self):
        case = model([250., 500.])
        before = solve(case)["samples"]
        case["exposure"]["far_offset_s"] += 30.e-6
        case["delays"][0]["delay_s"] += 30.e-6
        after = solve(case)["samples"]
        for a, b in zip(before, after):
            first = a["exposures"][0]
            shifted = b["exposures"][0]
            self.assertAlmostEqual(first["far_m"], shifted["far_m"], delta=1e-17)
            self.assertGreater(abs(first["near_m"] - shifted["near_m"]), 1e-9)
            self.assertAlmostEqual(shifted["window_s"][2], 120e-6)

    def test_equal_to_separate_shutter(self):
        separate = exposure()
        case = model([1000.])
        case.pop("delays")
        case["exposure"] = dict(windows_s=separate["windows_s"])
        actual = solve(case)["samples"][0]["exposures"]
        for a, b in zip(actual, solve(separate)["exposures"]):
            self.assertAlmostEqual(a["reading_rad"], b["reading_rad"], delta=1e-16)

    def test_geometry(self):
        case = model([1000.])
        for ids in ([0], [0, 1, 2], case["observe"][::-1], [0, case["observe"][1]]):
            with self.assertRaisesRegex(ValueError, "exposure"):
                solve(dict(case, observe=ids))
