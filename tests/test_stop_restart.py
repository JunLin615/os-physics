import unittest

from benchmarks.shoe_branches import model, roots
from os_physics.stop_starts import compare


class Retry(unittest.TestCase):
    def test_reject_warm_branch(self):
        case = model(1, 0.)
        settings = dict(depth=2, spread_K=1e-6, spread_N=1e-4)
        data = compare(case, [0., 15e6], restart=settings)
        self.assertTrue(data["complete"])
        self.assertEqual(len(data["accepted"]), 4)
        self.assertEqual(data["attempts"][0]["reason"], "spread")
        self.assertAlmostEqual(data["attempts"][0]["trials"][1]["mean_temperature_K"][0],
                               300+roots(1.)[-1][0], places=6)
        self.assertAlmostEqual(data["heat_J"], 0.)
        self.assertEqual(case["times_s"], [0., 1.])

    def test_partial_failure(self):
        case = model(1, 0.)
        case["stop_feedback"]["max_iterations"] = 2
        settings = dict(depth=1, spread_K=1e-6, spread_N=1e-4)
        data = compare(case, [0., 15e6], restart=settings)
        self.assertFalse(data["complete"])
        self.assertEqual(data["attempts"][-1]["reason"], "unresolved_start")
        self.assertNotIn("heat_J", data)
        with self.assertRaises(ValueError):
            compare(dict(case, fixed_K={"0": 300.}), [0., 1.], restart=settings)
