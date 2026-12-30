import math
import unittest

from benchmarks.shoe_reduced_heat import audit


class ThermalReduction(unittest.TestCase):
    def test_contribution_sum(self):
        result = audit()
        for name in ("assembled", "reduced"):
            row = result[name]
            self.assertAlmostEqual(math.fsum(row["contributions_K"].values()),
                                   row["difference_K"], delta=1e-26)
            self.assertLess(abs(row["difference_K"]), 1e-10)
        self.assertLess(abs(result["native"]["ulps"]), 10)
