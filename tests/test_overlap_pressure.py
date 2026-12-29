import json
from pathlib import Path
import unittest

from os_physics import solve


class Pressure(unittest.TestCase):
    def setUp(self):
        self.model = json.loads((Path(__file__).parents[1]/"examples/overlap.json").read_text())
        self.model["signed_pressure_Pa"] = dict(a=[-1, 1, 1, -1], b=[-1, -1, 1, 1, -.4])

    def test_crossed_half_squares(self):
        r = solve(self.model)
        for key in ("both_m2", "a_only_m2", "b_only_m2"):
            self.assertAlmostEqual(r["contact_area"][key], 2.5e-5, places=14)
        self.assertAlmostEqual(r["contact_area"]["disagreement_m2"], 5e-5, places=14)
        self.model.pop("signed_pressure_Pa")
        self.assertEqual(solve(self.model)["b"], r["b"])

    def test_thin_strip_and_neutral(self):
        fields = self.model["signed_pressure_Pa"]
        fields.update(a=[-9999, 1, 1, -9999], b=[0]*5)
        self.assertAlmostEqual(solve(self.model)["contact_area"]["a_only_m2"], 1e-8, places=16)
        fields["a"] = [0]*4
        self.assertEqual(solve(self.model)["contact_area"]["disagreement_m2"], 0.)
        fields["a"].pop()
        with self.assertRaises(ValueError):
            solve(self.model)
