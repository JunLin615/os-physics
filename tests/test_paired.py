from copy import deepcopy
import unittest

from benchmarks.paired_window import study
from os_physics.project import run


class Paired(unittest.TestCase):
    def test_correlation(self):
        for rho in (-1,0,1):
            result = run(study(rho), "ensemble")
            effect = result["comparison"]["effects"][0]
            self.assertAlmostEqual(effect["std_difference"]*1e6,20)
            self.assertAlmostEqual(effect["mean_difference"]*1e6,-80)
            self.assertAlmostEqual(effect["covariance_ab"]*1e12,24*(24+20*rho))
            self.assertAlmostEqual(effect["exceed_a"], (1+rho)/4)
            self.assertAlmostEqual(effect["exceed_b"], .5)
            self.assertAlmostEqual(effect["recovered"], (1+rho)/4)
            self.assertAlmostEqual(effect["newly_exceeds"], .5)
            self.assertAlmostEqual(effect["better"], .5)
            self.assertAlmostEqual(effect["mean_improvement"]*1e6, 2+2*rho)

    def test_ties(self):
        request = study(1)
        request["comparison"]["model"] = deepcopy(request["model"])
        effect = run(request, "ensemble")["comparison"]["effects"][0]
        self.assertEqual(effect["std_difference"], 0)
        self.assertEqual(effect["tied"], 1)
        self.assertEqual(effect["newly_exceeds"], 0)
        self.assertEqual(effect["recovered"], 0)

    def test_invalid(self):
        request = study(1)
        next(iter(request["comparison"]["criteria"].values()))["tie"] = -1
        with self.assertRaisesRegex(ValueError,"nonnegative"):
            run(request, "ensemble")
