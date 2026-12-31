import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.follower_solid import solve


def job():
    return json.loads((Path(__file__).parents[1]/"studies/follower_solid.json").read_text())


class Equilibrium(unittest.TestCase):
    def test_uniform(self):
        data = job()
        for b in data["bodies"].values():
            b["material"]["alpha_per_K"] = 0.
        # Zero Poisson ratio, two 1 cm thick blocks plus one penalty in series.
        data["steps"] = data["steps"][:1]
        loads = data["steps"][0]["loads"]
        loads["shoe"] = dict(translation_m=[0.,0.,-3e-6], fixed_K={"z-":305., "z+":305.})
        loads["left"] = dict(fixed_K={"z-":300., "z+":300.})
        row, = solve(**data)["history"]
        pressure = 3e-6/(2*.01/1e9 + 1/1e11)
        self.assertAlmostEqual(pressure, 1e5)
        hot = row["contact"]["bodies"]["shoe"]
        np.testing.assert_allclose(hot["force_N"], [0.,0.,pressure*1e-4], atol=1e-10)
        np.testing.assert_allclose(hot["moment_Nm"], [.05,-.05,0.], atol=1e-11)
        self.assertAlmostEqual(hot["heat_W"], -(500+.001*pressure)*1e-4*5)
        self.assertAlmostEqual(row["bodies"]["shoe"]["thermostat_J"], .3)
        for name in ("left", "shoe"):
            b = row["bodies"][name]
            np.testing.assert_allclose(np.array(b["stress_Pa"])[:,2], -pressure)
            np.testing.assert_allclose(b["reference_moment_balance_Nm"], 0., atol=1e-11)
            np.testing.assert_allclose(b["force_balance_N"], 0., atol=1e-9)

    def test_research_and_restart(self):
        data = job()
        result = solve(**data)
        first, second, last = result["history"]
        self.assertTrue(all(s["changed_partner"] and s["target"]=="right"
                            for s in second["contact"]["samples"]))
        self.assertLess(first["contact"]["bodies"]["shoe"]["heat_W"], 0.)
        self.assertGreater(second["contact"]["bodies"]["shoe"]["heat_W"], 0.)
        self.assertGreater(first["contact"]["bodies"]["shoe"]["force_N"][2], 10.)
        self.assertEqual(last["contact"]["closed_m2"], 0.)
        for row in result["history"]:
            for name,b in row["bodies"].items():
                np.testing.assert_allclose(b["force_balance_N"], 0., atol=1e-7)
                self.assertAlmostEqual(b["balance_J"], 0.)
            # Each 1 cm cube stores 1 J/K. Integrate its P1 temperature directly.
            energy = 0.
            for name,b in row["bodies"].items():
                t = np.array(b["temperature_K"])
                energy += (t[0]+t[7])/4 + sum(t[1:7])/12 - data["bodies"][name]["initial_K"]
            self.assertAlmostEqual(energy, .1*row["time_s"])
        steps = data.pop("steps")
        start = solve(**data, steps=steps[:1])
        restart = json.loads(json.dumps(start, allow_nan=False))["restart"]
        end = solve(**data, steps=steps[1:], restart=restart)
        self.assertEqual(end["history"], result["history"][1:])
        data["pairs"][0]["kn_Pa_m"] *= 2
        with self.assertRaisesRegex(ValueError, "mismatch"):
            solve(**data, steps=steps[1:], restart=restart)

    def test_diagnostics(self):
        data = job()
        with self.assertRaisesRegex(ValueError, "unresolved"):
            solve(**data, controls=dict(max_iterations=1))
        for p in data["pairs"]:
            p["search_m"] = 1e-8
        self.assertAlmostEqual(solve(**data)["history"][0]["contact"]["unmapped_m2"], 1e-4)
        data["bodies"]["left"]["fixed_axes"] = {}
        with self.assertRaisesRegex(ValueError, "restrain"):
            solve(**data)
