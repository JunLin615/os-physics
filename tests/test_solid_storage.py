import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


EXAMPLES = Path(__file__).parents[1]/"examples"


def group(**kwargs):
    return dict(dict(nodes=[0], mass_kg=1., source="synthetic",
                     csv_text="T_K,cp_J_kgK\n300,2\n310,20\n320,2"), **kwargs)


def case(**kwargs):
    return dict(dict(kind="thermal", power_W=[110], times_s=[0, 1], initial_K=[300],
                     path_energy=True, solid_storage=[group()]), **kwargs)


class SolidHeat(unittest.TestCase):
    def test_peak_and_reversed_crossings(self):
        # Newton without step control oscillates between table endpoints.
        self.assertEqual(solve(case())["temperature_K"], [310.])
        out = solve(case(power_W=[0, 0], times_s=[0, 1, 3], initial_K=[300, 320],
                         solid_storage=[group(nodes=[0, 1], mass_kg=[1, 2])],
                         extra_power_W=[[220, -440], [-110, 220]]))
        self.assertEqual(out["history_K"], [[300, 320], [320, 300], [300, 320]])
        self.assertEqual(out["intervals"][0]["paths"]["stored_J"], [220, -440])
        self.assertEqual(out["intervals"][1]["solid_J"], [220])

    def test_mixed_storage_and_sink(self):
        # 110 J into the solid. 10 J conducted to a node with 2 J/K
        # and 10 J moved to the thermostat.
        out = solve(case(power_W=[130, 0, 0], capacity_J_K=[0, 2, 0],
                         initial_K=[300]*3, fixed_K={"2": 300},
                         links=[[0, 1, 2], [0, 2, 1]]))
        np.testing.assert_allclose(out["temperature_K"], [310, 305, 300])
        row = out["intervals"][0]
        self.assertAlmostEqual(row["stored_J"], 120)
        self.assertAlmostEqual(row["sink_J"], 10)
        self.assertAlmostEqual(row["solid_J"][0], 110)

    def test_grid_budget_and_declared_mass(self):
        out = solve(json.loads((EXAMPLES/"thermal-solid-storage.json").read_text()))
        self.assertEqual(out["solid_storage"][0]["mass_kg"], [.002, .002])
        self.assertGreater(out["history_K"][2][0], 305)
        self.assertLess(out["temperature_K"][0], out["history_K"][2][0])
        for i, row in enumerate(out["intervals"]):
            self.assertLess(max(map(abs, row["paths"]["imbalance_J"])), 1e-9)
            self.assertAlmostEqual(row["stored_J"], row["solid_J"][0])
            for j in range(2):
                def energy(t):
                    x = t-300
                    if x < 0:
                        return .002*x*(500+5*x)
                    if x <= 5:
                        return .002*x*(500+30*x)
                    return 6.5+.002*(x-5)*(800-5*(x-5))
                expected = energy(out["history_K"][i+1][j])-energy(out["history_K"][i][j])
                self.assertAlmostEqual(row["paths"]["stored_J"][j], expected)

    def test_passive_constant_limit(self):
        data = json.loads((EXAMPLES/"sliding_passive.json").read_text())
        expected = solve(data)["thermal_feedback"]["replay"]["thermal"]["history_K"]
        net = data["network"]
        mass = net["capacity_J_K"][0]
        net["capacity_J_K"][0] = 0
        net["solid_storage"] = [group(csv_text="T_C,cp_J_kgK\n0,1\n100,1", mass_kg=mass)]
        out = solve(data)["thermal_feedback"]
        self.assertEqual(out["status"], "converged")
        np.testing.assert_allclose(out["replay"]["thermal"]["history_K"], expected,
                                   rtol=0, atol=1e-10)

    def test_coverage_and_double_counting(self):
        for change in (dict(capacity_J_K=[1]), dict(initial_K=[299]), dict(power_W=[221]),
                       dict(integrator="sparse_exponential"), dict(solid_storage=[group(), group()]),
                       dict(solid_storage=[group(mass_kg=0)]), dict(solid_storage=[group(source="")]),
                       dict(solid_storage=[group(csv_text="T_K,cp_J_kgK\n300,1\n310,-1")])):
            with self.subTest(change=change), self.assertRaises(ValueError):
                solve(case(**change))
