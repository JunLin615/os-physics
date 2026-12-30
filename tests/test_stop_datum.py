from copy import deepcopy
import unittest
from unittest.mock import patch

from benchmarks.stop_datum import case, summary
from os_physics import solve


class DisplacedDatum(unittest.TestCase):
    def test_absolute_invariance(self):
        for shifted in (False, True):
            model = case(shifted=shifted)
            before = deepcopy(model)
            direct = summary(solve(model))
            self.assertEqual(model, before)
            self.assertEqual(direct["boxes"]["inside"], 1)
            self.assertEqual(direct["holdouts"]["inside"], 1)
            relative = summary(solve(case(shifted=shifted, relative=True)))
            self.assertEqual(relative["holdouts"]["excluded"], int(shifted))
            for key in ("prediction_m_at_0.12", "prediction_m_at_0.18"):
                self.assertAlmostEqual(direct[key][0]-relative[key][0], shifted*40.e-9, places=16)

    def test_separated_neighborhood(self):
        model = case(shifted=True, relative=True, neighborhood=True)
        result = solve(model)
        self.assertEqual(result["possible_support_m"], [model["support_m"]])
        self.assertEqual(result["holdouts"][0]["status"], "excluded")
        self.assertEqual(result["boxes"][0]["status"], "unresolved")

    def test_three_coordinates_and_numerical_failure(self):
        model = case(depth=3, neighborhood=True)
        with patch("os_physics.solid.solve", side_effect=ValueError("clip_P1 equilibrium did not converge")):
            result = solve(model)
        self.assertEqual(len(result["boxes"]), 8)
        for box in result["boxes"]:
            self.assertEqual(box["status"], "unresolved")
            for key in ("gap_m", "stiffness_N_m3", "support_m"):
                lo, hi = model[key]
                a, b = box[key]
                self.assertAlmostEqual((b-a)/(hi-lo), .5)

    def test_invalid(self):
        for terms in ([], [[3, 1]], [[True, 1]], [[0, 1], [0, 1]], [[0, False]]):
            model = case()
            model["experiments"]["0.08"]["support_weights"] = terms
            with self.assertRaises(ValueError):
                solve(model)
