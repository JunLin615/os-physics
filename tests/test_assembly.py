import json
from pathlib import Path
from unittest import TestCase
import numpy as np
from os_physics import solve


class Coupled(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/assembly.json").read_text())

    def test_star(self):
        # Right tetrahedron gives 3 conductances k L/6 sharing node 0.
        out = solve(self.case)
        np.testing.assert_allclose(out["temperature_K"], [360,405,360,300])
        np.testing.assert_allclose(out["sink_W"], [0,0,0,1])
        np.testing.assert_allclose(out["flux_W_m2"], [[-4.5e6,0,6e6]], atol=1e-7)
        self.assertAlmostEqual(out["structure"]["displacement_m"][1][0],1.125e-6,places=13)
        self.assertAlmostEqual(out["balance_W"],0)

    def test_refuse_incomplete(self):
        with self.assertRaises(ValueError):
            solve(dict(self.case, fixed_K={}))
        self.case["absorption"]["points_m"][1][2] = 1e-6
        with self.assertRaisesRegex(ValueError, "uncovered"):
            solve(self.case)
