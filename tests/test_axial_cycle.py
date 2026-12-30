import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Cycle(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]/"examples"/"axial_cycle.json").read_text())

    def test_reversal(self):
        out = solve(self.case)
        self.assertEqual([r["event"] for r in out["crossings"]], ["enter", "leave", "enter"])
        c = dict(self.case, kind="axial_stop", bath_K=320., times_s=[0., 6.], method="Radau")
        del c["bath_steps"]
        ref = solve(c)
        self.assertAlmostEqual(out["crossings"][0]["time_s"], ref["touch_s"], delta=1e-7)
        cold = out["history"][1]
        self.assertEqual(cold["bath_K"], 290)
        self.assertLess(cold["inward_W"], 0)
        np.testing.assert_allclose(cold["temperature_K"], ref["history"][1]["temperature_K"], atol=2e-7, rtol=0)
        self.assertEqual(out["history"][2]["compression_N"], 0.)
        for row in out["history"]:
            self.assertAlmostEqual(row["inward_J"]+row["reversible_inward_J"], row["sensible_J"])
            self.assertAlmostEqual(row["displacement_m"][-1]+row["gap_m"], 2e-6+row["pressure_Pa"]/5e12, delta=1e-16)

    def test_detached_steps(self):
        from scipy.linalg import expm
        out = solve(dict(self.case, cells=4, gap_m=.001))
        self.assertEqual(out["crossings"], [])
        # Constant bath per segment. Propagate temperatures relative to that bath.
        D = np.diff(np.eye(4), axis=0)
        A = -10*(D.T@D)/.005
        A[-1,-1] -= 1/(1/4000+.0025/10)
        T = np.full(4, 300.)
        for i, ((start, bath), end) in enumerate(zip(self.case["bath_steps"], [6, 10, 15])):
            T = bath+expm(A*((end-start)/5000))@(T-bath)
            row = out["history"][[1, 3, 4][i]]
            np.testing.assert_allclose(row["temperature_K"], T, atol=1e-8, rtol=0)

    def test_hidden_pair(self):
        from os_physics.axial_cycle import _crossings
        class Step:
            t = np.array([0., 1.])
            def sol(self, t):
                return np.array([(t-.2)*(.3-t)])
        rows = list(_crossings(Step(), 0.))
        np.testing.assert_allclose([r["time_s"] for r in rows], [.2, .3])
        self.assertEqual([r["event"] for r in rows], ["enter", "leave"])

    def test_inputs(self):
        for change in (dict(bath_steps=[]), dict(bath_steps=[[0,320],[0,300]]),
                       dict(bath_steps=[[0,320],[15,300]]), dict(max_step_s=-1)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **change))
