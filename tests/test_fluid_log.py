import json
from pathlib import Path
import unittest

import numpy as np
from scipy.integrate import quad

from os_physics.calorimetry import solve


class FluidLog(unittest.TestCase):
    def setUp(self):
        case = json.loads((Path(__file__).parents[1]/"studies/calorimetry.json").read_text())
        case.pop("model")
        case.pop("uncertainty")
        case["rate"].pop("W_K_per_unit")
        case["rate"]["kg_s_per_unit"] = .001
        case["fluid"] = dict(source="synthetic", csv_text="T_C,cp_J_kgK\n19,3500\n21,4500\n23,4200\n26,5000")
        self.case = case

    def test_crossings(self):
        def power(t):
            cp = lambda x: np.interp(x,[19,21,23,26],[3500,4500,4200,5000])
            return (1+t)*.00025*quad(cp,20,20+2*t,points=[21,23])[0]
        q = [quad(power,i,i+1,points=[i+.5])[0] for i in range(2)]
        np.testing.assert_allclose(solve(**self.case)["coolant_J"],q,atol=1e-12)
        self.case["inlet"],self.case["outlet"] = self.case["outlet"],self.case["inlet"]
        np.testing.assert_allclose(solve(**self.case)["coolant_J"],-np.array(q),atol=1e-12)

    def test_constant_equivalence(self):
        self.case["fluid"]["csv_text"] = "T_K,cp_J_kgK\n290,4000\n300,4000"
        self.case["outlet"]["response_s"] = .5
        self.case["clock_study"] = dict(source="test",samples=[dict(probability=1.,clocks={})])
        data = solve(**self.case)
        self.assertAlmostEqual(data["clock_study"]["total_mean_J"],40/3)
        self.assertAlmostEqual(sum(data["probe"]["correction_J"]),4)

    def test_rejections(self):
        self.case["outlet"]["response_s"] = 2
        with self.assertRaisesRegex(ValueError,"outside fluid"):
            solve(**self.case)
        self.case["rate"].pop("kg_s_per_unit")
        with self.assertRaisesRegex(ValueError,"kg_s_per_unit"):
            solve(**self.case)
