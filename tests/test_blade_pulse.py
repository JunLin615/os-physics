import unittest

import numpy as np

from os_physics import examples, photonics, workflow
from os_physics._retrace import project


class Blade(unittest.TestCase):
    def test_ledger(self):
        fields = examples.solve("workflow/blade_pulse")["steps"]["mount"]["fields"]
        case = fields["case"]
        scan = case["metadata"]["beams"]["scan"]
        np.testing.assert_allclose(scan["blade_target_J"], [.2, 1.2, 0])
        jobs = photonics.stack_requests(case)
        self.assertEqual([job["ray"] for job in jobs], [1, 1])
        for j, state in enumerate(fields["result"]["history"]):
            self.assertAlmostEqual(state["stored_J"], scan["absorbed_J"][j], places=10)
        pulse = fields["vibration"]["pulse_heat"]
        self.assertAlmostEqual(pulse["blade_J"]["scan"], 12e-6, places=15)
        self.assertAlmostEqual(pulse["input_J"], pulse["absorbed_J"]["scan"]+pulse["friction_J"],
                               places=15)
        for row in fields["vibration"]["transient"][1:]:
            projection = row["heat"]["projections"]["scan"]
            blade, red = projection["hits"]
            self.assertEqual(blade["blade"], ["blade", "mount"])
            self.assertAlmostEqual(blade["reflected_W"], .15)
            self.assertAlmostEqual(sum(projection["nodal_W"][16:]), .6)
            self.assertAlmostEqual(sum(projection["nodal_W"][:16]), red["stack"]["absorbed_W"])

    def test_sweep(self):
        xyz = np.array([[0.,0,1],[1,0,1],[0,1,1],[0,0,.5],[1,0,.5],[0,1,.5]])
        calc = dict(points_m=[[.2,.2,1]], power_W=[.2],
                    optical=dict(beam_input=dict(rays=[dict(power_W=1)])))
        for offset, expected in [([0,0,0], .8), ([.3,0,0], .2), ([0,0,.6], .2)]:
            moved = xyz.copy()
            moved[3:] += offset
            q, _ = project(xyz, moved, np.full(6,300.), 0, "scan", np.array([[0,1,2]]),
                           np.array([0,0,1]), calc, 1., {}, {},
                           dict(face=["a","b"], absorptance=.8), {("a","b"):[[3,4,5]]})
            self.assertAlmostEqual(q.sum(), expected)

    def test_bad_absorptance(self):
        flow = examples.load("workflow/blade_pulse")
        flow["inputs"]["assembly"]["retrace"]["blades"]["scan"]["absorptance"] = 1.01
        with self.assertRaisesRegex(ValueError, "absorptance"):
            workflow.solve(**flow)
