import unittest
import numpy as np
from benchmarks.transient_contact import decay
from benchmarks.nonmatching import contact
from os_physics import solve


class ContactTime(unittest.TestCase):
    def test_one_node(self):
        case = decay(4)
        out = solve(case)
        self.assertAlmostEqual(out["capacity_J_K"][1], 1.)
        for j, step in enumerate(out["history"], start=1):
            expected = 10/1.25**j
            self.assertAlmostEqual(step["temperature_K"][1], 300 + expected)
            self.assertAlmostEqual(sum(step["heat_out_W"]), expected/30)
            self.assertAlmostEqual(step["rejected_J"], expected*.25)
            self.assertAlmostEqual(step["imbalance_J"], 0.)
        case["thermal"]["times_s"] = [0,1]
        with self.assertRaisesRegex(ValueError, "times_s"):
            solve(case)

    def test_insulated_pair(self):
        case = contact(1,2)
        n = len(case["structure"]["nodes_m"])
        case["thermal"].update(initial_K=[320]*8 + [290]*(n-8), fixed_K={},
                               capacity_J_m3K=[1e6], times_s=[0,.1,1])
        case["steps"] = [{},{}]
        out = solve(case)
        for step in out["history"]:
            self.assertAlmostEqual(step["stored_J"], 0.)
            self.assertEqual(step["rejected_J"], 0.)
            self.assertGreater(sum(step["heat_out_W"]), 0.)
            np.testing.assert_allclose(step["pressure_Pa"], 1e5)

    def test_opening(self):
        case = decay(2)
        case["steps"][1] = dict(support_m=[[2e-6,0,0]])
        cold, opened = solve(case)["history"]
        self.assertEqual(sum(opened["heat_out_W"]), 0.)
        self.assertAlmostEqual(opened["temperature_K"][1]-300,
                               (cold["temperature_K"][1]-300)/(1+5/15))
