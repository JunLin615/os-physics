import unittest

import numpy as np

from os_physics import examples, workflow


class ContactBeam(unittest.TestCase):
    def setUp(self):
        self.flow = examples.load("workflow/contact_scan")
        self.job = self.flow["inputs"]["assembly"]
        self.scan = self.job["beams"]["scan"]

    def test_scan(self):
        steps = workflow.solve(**self.flow)["steps"]
        mounted = steps["mount"]["fields"]
        scan = mounted["case"]["metadata"]["beams"]["scan"]
        np.testing.assert_allclose(scan["absorbed_J"], [.4,.8,0])
        xyz = np.asarray(mounted["case"]["structure"]["nodes_m"])
        for name, y in [("left",.00325), ("right",.00375)]:
            mapping = scan["calculations"][name]["mapping"]
            self.assertEqual(mapping["uncovered_indices"], [])
            np.testing.assert_allclose(np.asarray(mapping["nodal_power_W"]) @ xyz,
                                       .4*np.array([0,y,.007]))
        history = mounted["result"]["history"]
        np.testing.assert_allclose([s["stored_J"] for s in history], [.4,.8,0], atol=1e-12)
        self.assertLess(history[1]["structure"]["ties"][0]["tension_N"], 25)
        self.assertTrue(all(s["detected"] for s in steps["detector"]["fields"]["samples"]))

    def test_additive(self):
        self.job["beams"]["second"] = dict(self.scan, schedule=[None,"right","right"])
        self.job["stages"][1]["heaters"] = [dict(face=["cold","mount"],power_W=.5)]
        result = workflow.solve(**self.flow)["steps"]["mount"]["fields"]["result"]
        np.testing.assert_allclose([s["input_J"] for s in result["history"]], [.4,2.6,2.8])

    def test_unregistered_or_incomplete(self):
        placement = self.scan.pop("placement")
        with self.assertRaisesRegex(ValueError, "register"):
            workflow.solve(**self.flow)
        self.scan["placement"] = dict(placement, translation_m=[0,.0095,.007])
        with self.assertRaisesRegex(ValueError, "coverage"):
            workflow.solve(**self.flow)
        self.scan["schedule"] = ["left"]
        with self.assertRaisesRegex(ValueError, "schedule"):
            workflow.solve(**self.flow)
