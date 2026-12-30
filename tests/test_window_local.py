import unittest

from benchmarks.window_local import study


class Local(unittest.TestCase):
    def test_clock_and_drift(self):
        for bits in (20, 53):
            result = study(bits=bits)
            self.assertEqual(result["rank"], 4)
            self.assertLess(max(map(abs, result["relative_error"].values())), 1e-10)
            self.assertGreater(result["reference_m_sqrt_kg"]["mixed"],
                               result["reference_m_sqrt_kg"]["common"])

    def test_short_records(self):
        short = study(.01)
        self.assertGreater(short["reference_m_sqrt_kg"]["mixed"], .01)
        self.assertLess(abs(short["relative_error"]["mixed"]), 1.e-7)
        tiny = study(1.e-6)
        self.assertEqual(tiny["unresolved"], "rank loss")
        self.assertNotIn("computed_m_sqrt_kg", tiny)
