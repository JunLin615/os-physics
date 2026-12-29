import unittest

import numpy as np

from benchmarks.auxiliary_probe import compare


class LoadedPair(unittest.TestCase):
    def test_reference_and_common_bias(self):
        a, b = compare(), compare(bias=-.3)
        first, second = a["branches"]
        np.testing.assert_allclose(first["predicted_K"], a["independent_K"], atol=1e-9, rtol=0)
        self.assertAlmostEqual(first["offset_K"], .25)
        self.assertAlmostEqual(first["raw_chi2"], 625.)
        for key in ("profiled_chi2", "simultaneous_chi2"):
            self.assertAlmostEqual(second[key], b["branches"][1][key])
            self.assertGreater(second[key], 2700.)
            self.assertLess(first[key], 1e-10)

    def test_load_and_decoupling(self):
        self.assertGreater(compare(.03)["independent_K"][1][0]-compare(3.)["independent_K"][1][0], 2.)
        self.assertLess(compare(link=1e-10)["branches"][1]["profiled_chi2"], 1e-9)
        with self.assertRaises(ValueError):
            compare(auxiliary=0)
