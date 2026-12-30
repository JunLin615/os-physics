import json
from pathlib import Path
import unittest

import numpy as np
from os_physics import solve


class Rods(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1]/"examples"/"axial_bank_cycle.json"
        self.case = dict(json.loads(path.read_text()), cells=3, rtol=1e-6)

    def test_reduction_to_single_rod(self):
        c = dict(self.case, bath_steps=[[0,[320]*3], [6,[290]*3]])
        ref = dict(c, kind="axial_cycle", bath_steps=[[0,320],[6,290]],
                   area_m2=.0001, gap_m=2e-6,
                   stiffness_N_m3=1/(1/5e12+3*.0001/4e8))
        for field in ("support_N_m", "torsion_Nm_rad", "offset_m"):
            del ref[field]
        out = solve(c)
        for row, exact in zip(out["history"], solve(ref)["history"]):
            self.assertLess(abs(row["rotation_rad"]), 1e-15)
            np.testing.assert_allclose(row["compression_N"], exact["compression_N"], atol=.002)
            np.testing.assert_allclose(row["inward_J"], exact["inward_J"], atol=.0001)
            for temperature in row["temperature_K"]:
                np.testing.assert_allclose(temperature, exact["temperature_K"], atol=.0001, rtol=0)

    def test_coupled_balance(self):
        out = solve(self.case)
        for row in out["history"]:
            self.assertLess(row["residual_m"], 1e-14)
            for t, f, x in zip(row["temperature_K"], row["compression_N"], row["head_travel_m"]):
                overlap = (np.mean(t)-300)*4e-7-2e-6-x
                force = max(0., overlap)*.0001/(1/5e12+.02/7e10)
                self.assertAlmostEqual(force, f, delta=1e-6)
        self.assertLess(out["history"][2]["rotation_rad"], 0)
        self.assertGreater(out["history"][-1]["rotation_rad"], 0)

    def test_invalid(self):
        for opts in (dict(bath_steps=[[0,[310]]]), dict(gap_m=[0]), dict(cells=True),
                     dict(times_s=[0,3]), dict(area_m2=[0,1,2])):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **opts))
