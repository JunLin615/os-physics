import unittest

import numpy as np

from benchmarks.fixture_bath import case
from os_physics import solve


class FixtureBath(unittest.TestCase):
    def test_matches_gradient(self):
        model = case(slope=0)
        partitions = [b["faces"] for b in model["thermal_baths"]]+[model["structure"]["stops"][3]["faces"]]
        self.assertEqual(len(set(tuple(sorted(f)) for faces in partitions for f in faces)),40)
        result = solve(model)
        np.testing.assert_allclose(result["temperature_K"],model["initial_K"],atol=1e-10,rtol=0)
        row = result["intervals"][0]
        self.assertAlmostEqual(row["stored_J"],0.)
        self.assertAlmostEqual(row["stop_feedback"]["heat_J"],.02)
        self.assertAlmostEqual(sum(row["bath_J"]),.18)
        self.assertAlmostEqual(sum(row["thermostat_J"]),-.2)

    def test_fixed_point(self):
        model = case()
        coupled = solve(model)
        row = coupled["intervals"][0]
        law = model.pop("stop_feedback")
        force = coupled["structure"]["stop_resultants"][3]["force_N"][2]
        h = 2500.+25000.*force
        self.assertLess(abs(row["imbalance_J"]),1e-9)
        self.assertGreater(force,.034)
        # Direct triangle integration of the P1 temperature at the stop.
        stop = model["structure"]["stops"][law["stop"]]
        T = np.asarray(coupled["temperature_K"])
        loss = 0.
        for face in stop["faces"]:
            a,b,c = np.asarray(model["structure"]["nodes_m"])[face]
            area = np.linalg.norm(np.cross(b-a,c-a))/2
            loss += h*area*(T[face].mean()-law["bath_K"])*.5
        self.assertAlmostEqual(loss,row["stop_feedback"]["heat_J"],places=8)
        model["thermal_baths"].append(dict(faces=stop["faces"],h_W_m2K=h,bath_K=law["bath_K"]))
        frozen = solve(model)
        np.testing.assert_allclose(frozen["temperature_K"],T,rtol=0,atol=1e-9)
