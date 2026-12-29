import unittest

from benchmarks.probe_refits import compare, study


class ProbeRefits(unittest.TestCase):
    def test_common_bath(self):
        result = compare(study(), [((0,)*4, -.5), ((0,)*4, .5)])
        self.assertAlmostEqual(result["std_K"][1], .068326, places=5)
        self.assertLess(result["mean_K"][1], -.009)

    def test_unresolved(self):
        case = study()
        result = compare(case, [((0,)*4, 0.), ((0,)*4, -300.)])
        self.assertEqual(result["unresolved_fraction"], .5)
        self.assertNotIn("std_K", result)
        self.assertEqual(case["experiments"][0]["model"]["convection"][0][2], 300.)
