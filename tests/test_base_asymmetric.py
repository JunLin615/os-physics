from importlib.util import find_spec
import unittest

import numpy as np

from benchmarks.base_asymmetric import bound, study, real


class TwoSensors(unittest.TestCase):
    def test_distinct_linear_channels(self):
        report = bound([0., .03], lambda t: -t, second=lambda t: -2*t+.004)
        vertices = np.asarray(report["vertices_s"])
        shared = -vertices[:, 0]+2*vertices[:, 1]-.004
        for key, op, opposite in (("minimum", min, max), ("maximum", max, min)):
            row = report[key]
            self.assertAlmostEqual(row["witness_rad"], op(shared), places=13)
            exact = -opposite(vertices[:, 0])+2*op(vertices[:, 1])-.004
            lo, hi = row["independent_range_rad"]
            self.assertLessEqual(lo, exact)
            self.assertGreaterEqual(hi, exact)
            self.assertGreater(abs(exact-op(shared)), .001)

    @unittest.skipUnless(find_spec("skfem") and np.finfo(real).nmant > 52,
                         "requires scikit-fem and extended precision")
    def test_local_witnesses(self):
        result = study(1)
        self.assertAlmostEqual(result["sensors"]["second"]["coverage"], .5)
        for sensor in result["sensors"].values():
            self.assertLess(sensor["weight_error_per_m"], 1.e-13)
        for key in ("minimum", "maximum"):
            row = result[key]
            self.assertAlmostEqual(row["taylor_rad"], row["witness_rad"], places=14)
            lo, hi = row["independent_range_rad"]
            self.assertLessEqual(lo, row["independent_taylor_rad"])
            self.assertGreaterEqual(hi, row["independent_taylor_rad"])
