import json
from pathlib import Path
import unittest

from os_physics.panel_partition import solve


class ResponseBounds(unittest.TestCase):
    def test_one_uncertain_column(self):
        case = dict(source="synthetic", responses_K=dict(sensor=[0, 2, 0], held=[1, 1, 1]),
                    observations_K=dict(sensor=[.5, 1.5]),
                    response_errors_K=dict(sensor=[0, 1, 0], held=[0, .25, 0]))
        possible = solve(**case)
        self.assertAlmostEqual(possible["fractions"]["bead"][0], 1/6)
        self.assertEqual(possible["fractions"]["bead"][1], 1.)
        self.assertEqual(possible["predictions_K"]["held"], [.75, 1.25])
        self.assertEqual(possible["predictions_K"]["sensor"], [.5, 1.5])
        robust = solve(**case, require_all=True)
        self.assertEqual(robust["fractions"]["bead"], [.5, .5])
        self.assertEqual(robust["predictions_K"]["held"], [.875, 1.125])
        case["observations_K"]["sensor"][0] = .501
        self.assertFalse(solve(**case, require_all=True)["feasible"])

    def test_installed_example(self):
        path = Path(__file__).resolve().parents[1]/"studies"/"panel_partition.json"
        case = json.loads(path.read_text())
        base = solve(**case)
        self.assertNotIn("require_all", base)
        for mode in (False, True):
            result = solve(**case, response_errors_K={}, require_all=mode)
            self.assertEqual(result.pop("require_all"), mode)
            self.assertEqual(result, base)
        for errors in ({"unknown": [0]*3}, {"mid": [-1]*3}, {"mid": [0, 0]}):
            with self.assertRaises(ValueError):
                solve(**case, response_errors_K=errors)
