import unittest

from benchmarks.window_bias import study


class WindowBias(unittest.TestCase):
    def test_clocks(self):
        for scale, tol in ((1., 1e-10), (.01, 1e-8), (.0001, 2e-5)):
            row = study(scale)
            self.assertEqual(row["rank"], 4)
            self.assertGreater(row["reference_gain"]["mixed"], row["reference_gain"]["common"])
            self.assertLess(max(map(abs, row["relative_error"].values())), tol)

    def test_keep_rank_screen(self):
        row = study(1e-6)
        self.assertEqual(row["unresolved"], "rank loss")
        self.assertNotIn("computed_gain", row)

    def test_transient_and_changed_centers(self):
        for cutoff, varying in ((25., False), (None, True), (1.e6, True)):
            with self.subTest(cutoff=cutoff, varying=varying):
                row = study(.0001, cutoff=cutoff, varying=varying)
                self.assertEqual(row["rank"], 4)
                self.assertLess(max(map(abs, row["relative_error"].values())), 1e-9)
                if varying:
                    self.assertGreater(row["reference_gain"]["mixed"], 1.e6)
