import copy
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.sliding_study import compare


class BathHistory(unittest.TestCase):
    def setUp(self):
        self.case = dict(kind="thermal", power_W=[0], times_s=[0,1,3], initial_K=[300],
                         capacity_J_K=[2], convection=[[0,1,[320,280]],[0,1,300]])

    def test_exact(self):
        for method in ("exponential", "sparse_exponential"):
            result = solve(dict(self.case, integrator=method))
            mid = 310-10*np.exp(-1)
            end = 290+(mid-290)*np.exp(-2)
            np.testing.assert_allclose(result["history_K"], [[300],[mid],[end]], atol=1e-11, rtol=0)
            self.assertAlmostEqual(sum(x["environment_J"] for x in result["intervals"]), 2*(300-end))

    def test_fixed_radiation(self):
        self.case.update(convection=[], radiation=[[0,.5,.02,[310,290]]], fixed_K={"0":300})
        result = solve(self.case)
        for dt, sky, row in zip((1,2), (310,290), result["intervals"]):
            q = dt*.01*5.670374419e-8*(300**4-sky**4)
            self.assertAlmostEqual(row["environment_J"], q)
            self.assertAlmostEqual(row["sink_J"], -q)

    def test_moving_refinement(self):
        case = json.loads((Path(__file__).parents[1]/"examples/sliding_passive.json").read_text())
        network = case["network"]
        network.update(fixed_K={str(i):300 for i in range(5)}, convection=[[0,[1,0,1],[299,300,302]]],
                       radiation=[])
        original = copy.deepcopy(case)
        run = compare(case, 3)
        self.assertEqual(case, original)
        for mode in ("coarse", "fine"):
            self.assertAlmostEqual(run[mode]["energy"]["environment_J"], -1.5)
        network["convection"][0][-1] = [300]*4
        with self.assertRaisesRegex(ValueError, "bath history"):
            solve(case)

    def test_domain(self):
        for air in ([0,300], [300], [[300],[300]]):
            with self.assertRaisesRegex(ValueError, "bath"):
                solve(dict(self.case, convection=[[0,1,air]]))
        with self.assertRaisesRegex(ValueError, "bath"):
            solve(dict(self.case, times_s=None))

    def test_fan_switch(self):
        self.case.update(times_s=[0,1,2,3,4], convection=[[0,[0,2,2,4],[300,320,280,300]]],
                         path_energy=True)
        for method in ("exponential","sparse_exponential","backward_euler"):
            run = solve(dict(self.case,integrator=method))
            if method != "sparse_exponential":
                self.assertEqual(run["factorizations"], 2 if method == "backward_euler" else 3)
            t = 300
            for row, g, air in zip(run["intervals"], [0,2,2,4],[300,320,280,300]):
                decay = 1/(1+g/2) if method=="backward_euler" else np.exp(-g/2)
                end = air+(t-air)*decay
                self.assertAlmostEqual(row["paths"]["convection_J"][0], 2*(t-end))
                t = end
            self.assertAlmostEqual(run["temperature_K"][0], t)

    def test_parallel_baths(self):
        self.case.update(convection=[[0,[0,1],310],[0,[1,0],290]],
                         radiation=[[0,1,.01,[290,310]]], path_energy=True)
        run = solve(self.case)
        for step, row in enumerate(run["intervals"]):
            paths = row["paths"]
            self.assertEqual(paths["convection_J"][step], 0)
            self.assertAlmostEqual(sum(paths["convection_J"]+paths["radiation_J"]), row["environment_J"])

    def test_fan_domain(self):
        for g in ([1], [1,-1], [1,2,3]):
            with self.assertRaisesRegex(ValueError, "hA"):
                solve(dict(self.case,convection=[[0,g,300]]))
