from copy import deepcopy
import unittest

import numpy as np

from os_physics import examples, workflow
from os_physics._blade_sweep import sweep_group


class MultiBlade(unittest.TestCase):
    def test_secondary_crossing(self):
        # z=.3+x sends a +z ray along +x at z=.5. The collector covers
        # y=.2 for .8 s, missing both endpoints of the 2 s step.
        xyz = np.array([[0.,0,1],[1,0,1],[0,1,1],
                        [0,0,.3],[1,0,1.3],[0,1,.3],
                        [1,1,.3],[1,2,.3],[1,1,1.3]])
        calc = dict(points_m=[[.2,.2,1]], power_W=[.2],
                    optical=dict(beam_input=dict(rays=[dict(power_W=1)])))
        blades = [dict(face=["a","b"], absorptance=.8), dict(face=["c","d"], absorptance=.5)]
        surfaces = {("a","b"):[[3,4,5]], ("c","d"):[[6,7,8]]}
        sweep = sweep_group(blades, dict(times_s=[0,2], translation_m=[
            [[0,0,0],[0,0,0]], [[0,0,0],[0,-2,0]]]), surfaces)
        q, report = sweep.integrate(2., 2., xyz, xyz, np.full(9,300.), 0, "scan",
                                    np.array([[0,1,2]]), np.array([0,0,1]), calc,
                                    1., {}, {}, blades, surfaces)
        self.assertAlmostEqual(report["intercepted_J"], 2.)
        self.assertAlmostEqual(report["secondary_J"], .08)
        self.assertAlmostEqual(report["reflected_blade_J"], .32)
        self.assertAlmostEqual(report["blade_J"], 1.68)
        self.assertAlmostEqual(q[:3].sum(), 0.)
        np.testing.assert_allclose(q[6:], .04*np.array([.4,.4,.2]))

    def test_live_collector(self):
        flow = examples.load("workflow/swept_pulse")
        a = flow["inputs"]["assembly"]
        catch = a["bodies"]["catch"] = deepcopy(a["bodies"]["blade"])
        catch["mesh"]["placement"]["origin_m"] = [-.006, .002, 0]
        a["thermal"]["initial_K"]["catch"] = 300
        blades = a["retrace"]["blades"]
        blades["scan"] = [blades["scan"], dict(face=["catch", "mount"],
                                              absorptance=.5, source="Synthetic catcher")]
        s = a["vibration"]["transient"]["heat"]["blade_sweeps"]["scan"]
        s["translation_m"] = [[offset, [0,0,0]] for offset in s["translation_m"]]
        v = workflow.solve(**flow)["steps"]["mount"]["fields"]["vibration"]
        q = v["pulse_heat"]
        intercepted = q["intercepted_J"]["scan"]
        self.assertGreater(intercepted, 0)
        self.assertAlmostEqual(q["secondary_J"]["scan"], .1*intercepted, places=15)
        self.assertAlmostEqual(q["blade_J"]["scan"], .9*intercepted, places=15)
        self.assertAlmostEqual(q["reflected_blade_J"]["scan"], .1*intercepted, places=15)
        self.assertAlmostEqual(q["input_J"], q["stored_J"], places=12)
        self.assertAlmostEqual(q["input_J"], q["absorbed_J"]["scan"]+q["friction_J"]
                               +q["damping_J"], places=15)
        for obs in v["observations"].values():
            for row, sample in zip(v["transient"], obs["history"], strict=True):
                self.assertEqual(row["thermal_time_s"], sample["thermal_time_s"])

    def test_nearest_independent_of_order(self):
        from os_physics._retrace import project
        xyz = np.array([[0.,0,1],[1,0,1],[0,1,1],
                        [0,0,.3],[1,0,.3],[0,1,.3],
                        [0,0,.7],[1,0,.7],[0,1,.7]])
        calc = dict(points_m=[[.2,.2,1]], power_W=[.2],
                    optical=dict(beam_input=dict(rays=[dict(power_W=1)])))
        blades = [dict(face=["a","b"], absorptance=.8), dict(face=["c","d"], absorptance=.5)]
        for group in (blades, blades[::-1]):
            q, hits = project(xyz, xyz, np.full(9,300.), 0, "scan", np.array([[0,1,2]]),
                              np.array([0,0,1]), calc, 1., {}, {}, group,
                              {("a","b"):[[3,4,5]], ("c","d"):[[6,7,8]]})
            self.assertEqual(hits[0]["blade"], ["a","b"])
            self.assertNotIn("secondary", hits[0])
            self.assertAlmostEqual(q.sum(), .8)
