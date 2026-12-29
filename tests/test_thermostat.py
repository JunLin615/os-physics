import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


def case(name="assembly"):
    return json.loads((Path(__file__).resolve().parents[1]/f"examples/{name}.json").read_text())


class Thermostat(unittest.TestCase):
    def test_drive(self):
        c = case()
        c.update(times_s=[0,.01,.02],initial_K=[300]*4,capacity_J_m3K=[2.4e6],
                 fixed_K={"3":[300,320,290]},power_scale=[0,0])
        for nonlinear in (False,True):
            if nonlinear:
                c["capacity_law"] = dict(reference_K=[300],range_K=[[280,340]],slope_J_m3K2=[0])
            r = solve(c)
            self.assertEqual(r["thermostat_nodes"],[3])
            # Two identical spokes and one imposed tip. Solve the 2x2
            # backward Euler system independently by eliminating the spokes.
            ratio = .0001*60/.01
            x = y = 0.
            for i,tip in enumerate([20,-10]):
                x = (ratio*x+tip+2*ratio*y/(1+ratio))/(3+ratio-2/(1+ratio))
                y = (x+ratio*y)/(1+ratio)
                np.testing.assert_allclose(r["history_K"][i+1],300+np.array([x,y,y,tip]))
                audit = r["intervals"][i]
                self.assertAlmostEqual(audit["thermostat_J"][0],-audit["stored_J"])
                self.assertAlmostEqual(audit["imbalance_J"],0)
            self.assertGreater(audit["thermostat_J"][0],0)

    def test_all_fixed(self):
        c = case()
        c.update(times_s=[0,1], initial_K=[300]*4, fixed_K={str(i):[300,310] for i in range(4)},
                 capacity_J_m3K=[2.4e6],power_scale=[0],
                 capacity_law=dict(reference_K=[300],range_K=[[280,340]],slope_J_m3K2=[1e5]))
        r = solve(c)
        self.assertAlmostEqual(sum(r["intervals"][0]["thermostat_J"]),-2.9e6*10*1e-9/6)

    def test_named(self):
        c = case("thermal_parts")
        t = c["thermal"]
        t.update(times_s=[0,1], initial_K=300, fixed_K={"support":[300,315]},
                 capacity_J_m3K=dict(A=2e6,B=1e6))
        r = solve(c)
        self.assertAlmostEqual(r["anchors"]["support"]["mean_temperature_K"],315)
        for values in ([301,315],[300],[300,0],[]):
            t["fixed_K"]["support"] = values
            with self.assertRaisesRegex(ValueError,"fixed_K"):
                solve(c)
