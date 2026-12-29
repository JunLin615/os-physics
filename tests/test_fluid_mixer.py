import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.sliding import _bath_steps


class FluidMixer(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/fluid_mixer.json").read_text())
        self.stream = self.case["coolant_streams"][0]
        self.cold,self.warm = self.stream["feeds"]

    def test_restart(self):
        run = solve(self.case)
        first,stop,last = run["intervals"]
        # h(320)-h(300) = 22000. The mixed rise is half, the tank rise a quarter.
        self.assertAlmostEqual(first["mixers"][0]["inlet_K"],200+np.sqrt(12200))
        self.assertAlmostEqual(run["history_K"][1][0],200+np.sqrt(11100))
        self.assertIsNone(stop["mixers"][0]["inlet_K"])
        self.assertAlmostEqual(stop["stored_J"],0.)
        self.assertAlmostEqual(last["stored_J"],-5.5)
        np.testing.assert_allclose(first["mixers"][0]["feed_J"],[5.5,-16.5])
        for row in run["intervals"]:
            self.assertAlmostEqual(sum(row["mixers"][0]["feed_J"]),sum(row["coolant_J"][0]))
            self.assertAlmostEqual(row["imbalance_J"],0.)

    def test_steady(self):
        self.cold["mass_rate_kg_s"] = .003
        self.warm["mass_rate_kg_s"] = .001
        self.stream["nodes"] = [0,1]
        self.stream.pop("inventory_kg")
        self.stream["fluid"]["csv_text"] = "T_K,cp_J_kgK\n300,1200\n310,1100\n320,1100"
        model = dict(kind="thermal",coolant_streams=[self.stream],power_W=[23.5,22])
        result = solve(model)
        # 0.001*22500 + 23.5 = 46 W -> 11500 J/kg at node 0.
        np.testing.assert_allclose(result["temperature_K"],[310,315])
        np.testing.assert_allclose(result["mixers"][0]["feed_W"],[51,-5.5])
        self.assertAlmostEqual(sum(result["coolant_W"][0]),45.5)
        self.cold["mass_rate_kg_s"] = 0
        self.warm["mass_rate_kg_s"] = 0
        with self.assertRaises(ValueError):
            solve(model)

    def test_refine(self):
        self.warm["inlet_K"] = [320,310,300]
        fine = _bath_steps(self.case,3,[0,0,1,1,2,2])
        run = solve(dict(fine,times_s=np.linspace(0,3,7).tolist()))
        for row,expected in zip(run["intervals"],[.002,.002,0,0,.002,.002]):
            self.assertAlmostEqual(row["mixers"][0]["mass_rate_kg_s"],expected)
        self.assertEqual(self.warm["inlet_K"],[320,310,300])

    def test_invalid_inputs(self):
        for patch in [dict(mass_rate_kg_s=0),dict(inlet_K=300),dict(feeds=[self.warm]),
                      dict(feeds=[self.cold,dict(self.warm,source="")])]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,coolant_streams=[dict(self.stream,**patch)]))
        for rate in [-1,[.01],[.01,0,-.01]]:
            self.cold["mass_rate_kg_s"] = rate
            with self.assertRaises(ValueError):
                solve(self.case)
        self.cold.update(mass_rate_kg_s=0,inlet_K=280)
        with self.assertRaises(ValueError):
            solve(self.case)
