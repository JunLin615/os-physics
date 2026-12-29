import json
from pathlib import Path
import unittest

import numpy as np
from os_physics import solve
from benchmarks.isothermal import slab


class Equal(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/assembly.json").read_text())
        self.case.update(fixed_K={"0": 300}, isothermal_groups=[[1,2]])

    def test_steady(self):
        out = solve(self.case)
        np.testing.assert_allclose(out["temperature_K"], [300,322.5,322.5,300])
        np.testing.assert_allclose(out["isothermal"][0]["into_group_W"], [.375,-.375])
        self.assertAlmostEqual(out["residual_W"], 0)
        self.assertAlmostEqual(out["balance_W"], 0)

    def test_transient(self):
        self.case.update(times_s=[0,.001,.003], initial_K=[300]*4, capacity_J_m3K=[1e6],
                         power_scale=[1,0])
        result = solve(self.case)
        cap, conductance = 2*1e-3/24, 2*.1/6
        rise = 0
        for j, dt in enumerate((.001,.002)):
            rise = (cap*rise+dt*(.75 if j==0 else 0))/(cap+dt*conductance)
            np.testing.assert_allclose(result["history_K"][j+1][1:3], 300+rise)
            step = result["intervals"][j]
            self.assertAlmostEqual(step["imbalance_J"], 0)
            self.assertAlmostEqual(step["isothermal"][0]["balance_W"], 0)
        self.case["initial_K"][2] = 301
        with self.assertRaisesRegex(ValueError, "uniform"):
            solve(self.case)

    def test_reject(self):
        for groups in ([[0,1]], [[1,2],[2,3]], [[2]], [[2,2]], [[-1,2]]):
            with self.assertRaisesRegex(ValueError, "isothermal"):
                solve(dict(self.case, isothermal_groups=groups))

    def test_reduced(self):
        result = solve(slab(2))
        a,b = result["metadata"]["probe"]
        self.assertEqual(result["temperature_K"][a], result["temperature_K"][b])
        self.assertAlmostEqual(result["temperature_K"][a]-273.15, 17.28131428)

    def test_link_cut(self):
        plane = dict(origin_m=[.0005,0,0], normal=[1,0,0], side="plus")
        self.case["heat_sections"] = dict(forward=plane, back=dict(plane, normal=[-1,0,0]),
                                          outside=dict(plane, origin_m=[0,0,.0005], normal=[0,0,1]))
        result = solve(self.case)
        for key, sign in (("forward", -1), ("back", 1)):
            report = result["heat_sections"][key]
            self.assertAlmostEqual(report["nodal_cut_W"], sign*.375)
            self.assertAlmostEqual(report["isothermal_cut_W"][0], sign*.375)
            self.assertAlmostEqual(report["bulk_plus_isothermal_W"], sign*.75)
        self.assertEqual(result["heat_sections"]["outside"]["isothermal_cut_W"], [0])
        self.case.update(times_s=[0,.001,.003], initial_K=[300]*4, capacity_J_m3K=[1e6],
                         snapshot_indices=[0,1,2], power_scale=[1,0])
        initial, hot, cold = [step["heat_sections"]["forward"] for step in solve(self.case)["snapshots"]]
        self.assertIsNone(initial["bulk_plus_isothermal_W"])
        self.assertIsNone(initial["isothermal_cut_W"])
        self.assertAlmostEqual(hot["isothermal_cut_W"][0], -.375)
        self.assertAlmostEqual(cold["isothermal_cut_W"][0], 0.)
