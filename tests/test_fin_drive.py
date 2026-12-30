import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class BeadDrive(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/fin_drive.json").read_text())

    def test_reciprocity(self):
        direct = solve(self.case)["windows"]
        reverse = solve(dict(self.case,bead_power_W=[[0],[.001]]))["windows"]
        for a,b in zip(direct,reverse):
            self.assertAlmostEqual(a["mean_K"][1],b["mean_K"][0],places=12)
            self.assertGreater(a["mean_K"][1],0.)

    def test_mode_sum(self):
        # Both beads contact the full span. One finite rod cell closes the mean.
        self.case["probes"][0].pop("lead_capacity_J_K")
        for p in self.case["probes"]:
            p["span_m"] = [0,.15]
        self.case.update(power_W=[.1],bead_power_W=[[.001],[-.0002]])
        ref = solve(self.case)["windows"]
        del self.case["windows_s"]
        self.case.update(kind="fin_loaded",cells=1,times_s=[0,2,4,10,12,20,22],
                         power_W=[.1]+[0]*5,bead_power_W=[[.001]+[0]*5,[-.0002]+[0]*5])
        for j,row in enumerate(solve(self.case)["probes"]):
            np.testing.assert_allclose(row["residual_J"],0.,atol=1e-12)
            for gate,i in zip(ref,[0,1,3,5]):
                self.assertAlmostEqual(row["exposure_K"][i],gate["mean_K"][j],places=10)

    def test_property_bound(self):
        self.case.update(windows_s=[[0.,2.]],probe_ranges=[dict(contact_W_K=[.0099,.0101]),{}])
        ref = solve(self.case)["windows"][0]
        del self.case["probe_ranges"]
        for g in (.0099,.0101):
            self.case["probes"][0]["contact_W_K"] = g
            r = solve(self.case)["windows"][0]
            error = abs(np.array(ref["mean_K"])-r["mean_K"])
            self.assertTrue(np.all(error < ref["parameter_bound_K"]))

    def test_shape(self):
        for rows in ([[0]],[[0,1],[0,1]],[[0],[True]]):
            with self.assertRaises(ValueError):
                solve(dict(self.case,bead_power_W=rows))
