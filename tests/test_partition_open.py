import unittest
import numpy as np
from os_physics import project
from test_partition_response import opening


def job():
    j = opening(0.)
    j["edits"][1]["advance"]["follower"]["opening_time_s"] = 1e-10
    return j


class Opening(unittest.TestCase):
    def test_heat(self):
        result = project.run(job(),"partition_history")["history"][1]["interval"]
        self.assertEqual(result["substeps"],4)
        first,closed,event,last = result["contact_steps"]
        root = event["opening_root"]
        self.assertEqual(len(root["sites"]),3)
        expected = 2/3+.001/.011/3
        lo,hi = root["bracket_s"]
        self.assertLessEqual(hi-lo,1e-10)
        self.assertAlmostEqual(hi,expected,9)
        self.assertAlmostEqual(event["elapsed_s"],hi)
        self.assertAlmostEqual(event["contact"]["released_J"],.001,12)
        self.assertAlmostEqual(result["contact_J"],.049,12)
        self.assertAlmostEqual(result["imbalance_J"],0.,10)
        self.assertAlmostEqual(sum(r["dt_s"] for r in (first,closed,event,last)),1.)
        for step,normal in ((closed,50.),(event,0.),(last,0.)):
            force = np.array(step["structure"]["reaction_N"])[:5].sum(axis=0)
            self.assertAlmostEqual(force[2],-normal,9)
        self.assertLess(sum(s["heat_W"] for s in event["contact"]["samples"]),0.)
        self.assertEqual(sum(s["heat_W"] for s in last["contact"]["samples"]),0.)
        self.assertEqual(last["contact"]["released_J"],0.)
