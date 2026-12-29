import unittest
import numpy as np

from benchmarks.spatial_budget import differences, evaluate, plate


class Budget(unittest.TestCase):
    def test_common_coordinates_and_dark(self):
        locations = []
        for n in (1,2):
            case = plate(n, dict(frame="bench", source="dark", points_m=[[0,0,0]],
                                 power_W=[0], total_W=0))
            locations.append(np.array(case["structure"]["nodes_m"])[case["observe"]])
            out = evaluate(case)
            self.assertAlmostEqual(out["peak_K"], 300.)
            self.assertAlmostEqual(out["tilt_y_rad"], 0., places=12)
        np.testing.assert_array_equal(locations[0], locations[1])
        self.assertEqual(len(locations[0]), 15)

    def test_cross_difference(self):
        rows = {key:dict(value=v) for key,v in zip(
            ("s1_n1","s8_n1","s1_n2","s8_n2"), [0,-1,2,4])}
        self.assertEqual(differences(rows,"value"),
                         dict(optics_at_n1=-1, optics_at_n2=2, mesh_at_s1=2, mesh_at_s8=5,
                              interaction=3, diagonal=4))
