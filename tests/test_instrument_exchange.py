import unittest

import numpy as np

from os_physics import examples, solve


class Instruments(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.step = examples.solve("workflow/instrument")["steps"]["surface"]

    def test_pose_and_power(self):
        fields = self.step["fields"]
        optics = fields["optics"]
        vertices = np.asarray(fields["render"]["objects"][0]["vertices"])
        world = np.array(optics["local_mm"]) @ np.array(optics["rotation"]).T + optics["translation_mm"]
        np.testing.assert_allclose(world, vertices, atol=1e-12, rtol=0)
        self.assertEqual(len(fields["mapping"]["temperature_K"]), 5)
        hits = dict(points_mm=[vertices[0].tolist(), [100,100,100]], power_W=[.2, .3], total_W=.5)
        power = solve(dict(self.step["case"], absorbed=hits))["return_heat"]
        self.assertAlmostEqual(power["mapped_W"], .2)
        self.assertAlmostEqual(power["unmapped_W"], .3)
        self.assertAlmostEqual(power["nodal_power_W"][0], .2)
        self.assertEqual(power["nodes"], self.step["case"]["observation"]["nodes"])

    def test_no_partial_geometry(self):
        from copy import deepcopy
        case = deepcopy(self.step["case"])
        case["packet"]["instances"][0]["vertices_mm"][3][0] += 1
        fields = solve(case)
        self.assertEqual(fields["mapping"]["uncovered_indices"], [3])
        self.assertIsNone(fields["render"])
        self.assertIsNone(fields["optics"])
