import json
from pathlib import Path
import unittest
from unittest.mock import patch

from os_physics import solve, _stops


class DetachedFactor(unittest.TestCase):
    def test_initial_tangent(self):
        for order in (1, 2):
            for delta, expected in ((2., 1), (10., 2)):
                model = json.loads((Path(__file__).parents[1]/"examples/stop.json").read_text())
                model["order"] = order
                model["anchors"]["right"]["stop"]["gap_m"] = 1e-6
                model["thermal"]["fixed_K"] = dict(left=300+delta, right=300+delta)
                with patch.object(_stops, "factor", wraps=_stops.factor) as factor:
                    result = solve(model)
                self.assertEqual(factor.call_count, expected)
                force = result["anchors"]["right"]["stop_resultant"]["normal_force_N"]
                free = .6*2e-5*delta*.02
                self.assertAlmostEqual(force, -max(0., free-1e-6)/(1/5e8+.6**2/3.5e8))
