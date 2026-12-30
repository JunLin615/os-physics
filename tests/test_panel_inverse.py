from fractions import Fraction
import unittest

from os_physics.panel_partition import solve


class PartitionIntervals(unittest.TestCase):
    def test_outward_bounds(self):
        result = solve(source="unit", responses_K={"b": [0, 3, 0], "r": [0, 0, 3],
                                                   "held": [0, 1, 1]},
                       observations_K={"b": [1, 1], "r": [1, 1]})
        self.assertTrue(result["feasible"])
        self.assertEqual(len(result["vertices"]), 1)
        for a, b in result["fractions"].values():
            self.assertLess(a, Fraction(1, 3))
            self.assertGreater(b, Fraction(1, 3))
        a, b = result["predictions_K"]["held"]
        self.assertLess(a, Fraction(2, 3))
        self.assertGreater(b, Fraction(2, 3))

    def test_collinear_and_inconsistent(self):
        rows = dict(first=[300, 301, 301], second=[305, 307, 307], held=[-1, 1, 0])
        bounds = dict(first=[300.25]*2, second=[305.5]*2)
        r = solve(source="unit", responses_K=rows, observations_K=bounds)
        self.assertEqual(r["vertices"], [[.75, 0., .25], [.75, .25, 0.]])
        self.assertEqual(r["predictions_K"]["held"], [-.75, -.5])
        bounds.update(second=[305.50000001, 306.])
        r = solve(source="unit", responses_K=rows, observations_K=bounds)
        self.assertFalse(r["feasible"])
        self.assertNotIn("predictions_K", r)

    def test_uninformative(self):
        r = solve(source="unit", responses_K={"a": [1]*3}, observations_K={"a": [1, 1]})
        self.assertEqual(r["fractions"]["solid"], [0, 1])
        self.assertEqual(len(r["vertices"]), 3)
        for obs in ({}, {"missing": [1, 2]}, {"a": [2, 1]}, {"a": [0, float("nan")]}):
            with self.assertRaises(ValueError):
                solve(source="unit", responses_K={"a": [1]*3}, observations_K=obs)
