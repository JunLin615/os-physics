import unittest

from benchmarks.base_probe_patch_lag import study
from benchmarks.base_probe_ritz_integrals import study as analytic


class CoupledDefect(unittest.TestCase):
    def test_estimator_matches_independent_assembly(self):
        row = study(1, 2, 9, 10, offset=.03, parts=1, slices=2, endpoint=.000001, defect=True)
        self.assertIsNone(row["cut_check"])
        self.assertGreater(row["endpoint_margin_m"], 0.)
        self.assertGreater(row["q2_defect"]["total_m"][0], 0.)
        self.assertAlmostEqual(row["ritz_defect"]["estimate_m"], analytic(2)["estimate_m"],
                               delta=1e-15)
        with self.assertRaises(ValueError):
            study(1, 2, 9, 10, offset=.03, endpoint=.004)
