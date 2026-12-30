from itertools import product
import unittest
from unittest.mock import patch

from benchmarks.fixture_ramp_damping import check, force_effect, report


class RampDamping(unittest.TestCase):
    def test_all_force_corners(self):
        boxes = [dict(lower_N=i, upper_N=i+i/10) for i in (5., 3., 2., 4.)]
        signs = (1, -1, -1, 1)
        values = [sum(x*y for x, y in zip(p, signs)) for p in product(*(b.values() for b in boxes))]
        self.assertEqual(force_effect(boxes, signs), dict(lower_N=min(values), upper_N=max(values)))

    def test_interaction_on_linear_angle(self):
        traces = [[dict(time_s=t, tilt_nrad=x*t, tilt_rate_nrad_s=x) for t in (0., 1.)]
                  for x in (1., 3., 4., 2.)]
        bounds = [[dict(lower_N=x, upper_N=x) for x in (1., 3., 4., 2.)]]
        effect = report(traces, bounds, (.25, .75))
        for key, value in dict(mass=2., bulk=3., interaction=-4., total=1.).items():
            self.assertAlmostEqual(effect[key]["window"]["mean_nrad"], value/2)
            self.assertEqual(effect[key]["force_N"][0]["lower_N"], value)
            self.assertEqual(effect[key]["final_nrad"], value)

    def test_invalid_parameters_and_failure(self):
        for kwargs in (dict(steps=0), dict(alpha=-1.), dict(beta=-1.), dict(depth=-1)):
            with self.assertRaises(ValueError):
                check(**kwargs)
        with patch("benchmarks.fixture_ramp_damping.prepare", return_value=dict(unresolved="root")):
            self.assertEqual(check()["unresolved"], "root")
