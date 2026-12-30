from fractions import Fraction as F
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from benchmarks.panel_many import check, study
from os_physics.panel_jump import solve


class Many(unittest.TestCase):
    def test_support_and_witness(self):
        data = json.loads((Path(__file__).parents[1]/"studies/panel_jump.json").read_text())
        exact = solve(**data)["checks"]
        for r, other in zip(study(data), exact, strict=True):
            self.assertEqual(r["models"], other["models"])
            self.assertEqual(r["separate"], other["first_overlap"] is None)
            if not r["separate"]:
                self.assertEqual(r["first_overlap"], other["first_overlap"])
                witness = r["rational"]
                a, b, c, d = map(F, witness["gains"])
                u, v = map(F, witness["bias_K"])
                x, y = (data["models"][name] for name in r["models"])
                for model, bias in ((x, u), (y, v)):
                    lo, hi = model["bias_K"]
                    self.assertTrue(lo <= bias <= hi)
                i, j = r["indices"]
                for t, z in enumerate(witness["difference_K"]):
                    delta = (a*F(x["step_K"][t])+(b-a)*F(x["delayed_K"][i][t])+u
                             -c*F(y["step_K"][t])-(d-c)*F(y["delayed_K"][j][t])-v)
                    self.assertEqual(delta, F(z))
                    self.assertLessEqual(abs(delta), 2*F(data["allowance_K"]))

    def test_fixed_and_pending(self):
        x = dict(step_K=[1.]*6, delayed_K=[[0.]*6], bias_K=[0., 0.])
        y = dict(x, step_K=[1.]*5+[2.])
        self.assertEqual(check(x, y, 0, 0, 0., .25)["minimum_gap_K"], [.5, .5])
        self.assertEqual(check(x, x, 0, 0, 0., 0.)["first_overlap"], [0., 0.])
        with patch("benchmarks.panel_many.optimize", return_value=None):
            self.assertIn("unresolved", check(x, x, 0, 0, 0., 0.))
