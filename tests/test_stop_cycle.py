from unittest import TestCase

import numpy as np

from benchmarks.stop_cycle import cycle, check
from os_physics import solve


class StopCycle(TestCase):
    def test_bias(self):
        nominal = check(0,0)
        np.testing.assert_allclose(nominal["normal_N"],check(.25,-.25)["normal_N"])
        self.assertEqual(nominal["normal_N"][1],0.)
        common = check(.25,.25)
        self.assertAlmostEqual(common["normal_N"][1],-6.6037735849)
        work = common["interval_work_J"]
        self.assertIsNone(work[0])
        self.assertGreater(work[3],0.)
        self.assertAlmostEqual(sum(work[1:]),0.,places=15)

    def test_subsample(self):
        for name,spec in [("foundation",dict(stiffness_N_m3=5e12)),
                          ("roller",dict(normal=[1,0,0]))]:
            case = cycle(0,0)
            right = case["anchors"]["right"]
            del right["stop"]
            right[name] = spec
            case["thermal"]["snapshot_indices"] = [4,2]
            result = solve(case)
            anchor = result["anchors"]["right"]
            first,last = anchor[name+"_history"]
            self.assertEqual([first["index"],last["index"]],[2,4])
            self.assertEqual(last["force_N"],anchor[name+"_resultant"]["force_N"])
            if name == "foundation":
                self.assertAlmostEqual(last["interval_work_on_solid_J"],first["energy_J"])
                self.assertGreater(first["energy_J"],0.)
            else:
                self.assertNotIn("interval_work_on_solid_J",last)
                self.assertAlmostEqual(first["normal_force_N"],-1400.)
