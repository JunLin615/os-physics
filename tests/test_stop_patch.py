from unittest import TestCase

import numpy as np

from benchmarks.stop_patch import case
from benchmarks.stop_bath import case as cooled
from os_physics.project import run
from os_physics import solve


class LocalHeat(TestCase):
    def test_tilt(self):
        data = case()
        result = run(data,"stop_patch")
        # Area 5e-5 m², triangular pressure from 0 to 25 MPa over the warm half.
        self.assertAlmostEqual(result["compression_N"],625.)
        self.assertAlmostEqual(result["conductance_W_K"],.25)
        self.assertAlmostEqual(result["heat_W"],.25*(5+5*2/3))
        self.assertAlmostEqual(result["result"]["fields"]["balance_W"],0.)
        x = np.array(result["points_m"])
        np.testing.assert_allclose(result["pressure_Pa"],5e12*np.maximum(0,.001*x[:,1]-5e-6))
        model = data["model"]
        model["thermal"]["thermal_baths"] = dict(shoe=dict(h_W_m2K=2500,bath_K=300))
        self.assertAlmostEqual(solve(model)["fields"]["thermal_baths"][0]["heat_W"],1.25)

    def test_uniform_feedback(self):
        data = cooled()
        lumped = run(data,"stop_bath")
        del data["bracket_N"]
        data["slope_W_m2K_Pa"] = data.pop("slope_W_m2K_N")*1e-4
        result = run(data,"stop_patch")
        self.assertAlmostEqual(result["heat_W"],lumped["heat_W"],places=8)
        self.assertAlmostEqual(result["compression_N"],lumped["compression_N"],places=5)
        self.assertAlmostEqual(solve(result["result"]["case"])["thermal_baths"][0]["heat_W"],
                               result["heat_W"])
        with self.assertRaisesRegex(RuntimeError,"mismatch"):
            run(dict(data,max_iterations=1),"stop_patch")
