import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class FluidNetwork(unittest.TestCase):
    def setUp(self):
        self.examples = Path(__file__).parents[1]/"examples"
        self.case = json.loads((self.examples/"fluid_network.json").read_text())
        self.stream = self.case["coolant_streams"][0]

    def test_stop_restart(self):
        result = solve(self.case)
        np.testing.assert_allclose(result["history_K"][1], [310,300])
        # H(T)-H(300) = 1000 x + 5 x² where x = T-300.
        self.assertAlmostEqual(result["temperature_K"][1], 200+np.sqrt(11050))
        a,b = result["intervals"]
        np.testing.assert_allclose(a["paths"]["stored_J"], [10.5,0])
        np.testing.assert_allclose(b["paths"]["stored_J"], [0,5.25])
        np.testing.assert_allclose(b["coolant_J"], [[10.5,-5.25]])
        for row in [a,b]:
            self.assertAlmostEqual(row["imbalance_J"], 0)
            np.testing.assert_allclose(row["paths"]["imbalance_J"], 0, atol=1e-9)

    def test_series_and_independent_stream(self):
        self.stream.pop("inventory_kg")
        self.stream["mass_rate_kg_s"] = .001
        other = dict(nodes=[2],capacity_rate_W_K=1,inlet_K=300,source="synthetic")
        run = solve(dict(kind="thermal",power_W=[10.5,11.5,5],coolant_streams=[other,self.stream]))
        np.testing.assert_allclose(run["temperature_K"], [310,320,305])
        np.testing.assert_allclose(run["coolant_W"][0], [5])
        np.testing.assert_allclose(run["coolant_W"][1], [10.5,11.5])

    def test_fixed_volume(self):
        result = solve(dict(self.case,fixed_K={"1":300}))
        self.assertAlmostEqual(result["intervals"][1]["sink_J"], 10.5)
        self.assertAlmostEqual(result["intervals"][1]["imbalance_J"], 0)

    def test_limits(self):
        for patch in [dict(capacity_J_K=[1,1]),dict(initial_K=[280,310]),
                      dict(power_W=[1000,0]),dict(integrator="sparse_exponential"),
                      dict(coolant_streams=[self.stream,self.stream])]:
            with self.assertRaises(ValueError):
                solve(dict(self.case, **patch))
        for patch in [dict(inventory_kg=[0,1]),dict(inlet_K=335),dict(capacity_rate_W_K=1)]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,coolant_streams=[dict(self.stream, **patch)]))

    def test_passive_auxiliary(self):
        case = json.loads((self.examples/"sliding_passive.json").read_text())
        network = case["network"]
        network["power_W"].append(0)
        network["capacity_J_K"].append(0)
        network["initial_K"].append(300)
        self.stream.update(nodes=[5],mass_rate_kg_s=[.00001,0,.00001],inventory_kg=[.000002])
        network.update(path_energy=True,links=[[0,5,.006]],coolant_streams=[self.stream])
        for row in case["thermal_closure_m_K"]:
            row.append(0)
        fb = solve(case)["thermal_feedback"]
        self.assertEqual(fb["status"],"converged")
        for heat in fb["replay"]["thermal"]["intervals"]:
            self.assertAlmostEqual(heat["paths"]["stored_J"][5]+heat["coolant_J"][0][0],
                                   heat["paths"]["link_J"][0])
