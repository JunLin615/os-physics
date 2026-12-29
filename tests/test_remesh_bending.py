import unittest

import numpy as np

from benchmarks.remesh_bending import case, compare, E, L, KAPPA


class Manufactured(unittest.TestCase):
    def test_crossed(self):
        for plane, layers in ((2, 1), (2, 2), (4, 1), (4, 2)):
            row = compare(plane, layers, 2)
            self.assertAlmostEqual(row["heat_out_W"], 1.)
            self.assertLess(row["max_temperature_error_K"], 1e-9)
            self.assertLess(row["max_displacement_error_m"], 1e-15)
            self.assertLess(row["centroid_stress_rms_Pa"], 1e-3)
        self.assertGreater(compare(2, 2, 1)["centroid_stress_rms_Pa"], 1e6)

    def test_couple(self):
        for order in (1, 2):
            s = case(2, 1, order)["structure"]
            points = np.array(s["nodes_m"])
            loads = np.array(s["loads_N"])
            for pair, force in s["midpoint_loads_N"]:
                points = np.vstack((points, points[pair].mean(axis=0)))
                loads = np.vstack((loads, force))
            for x, sign in ((0, 1), (L, -1)):
                end = points[:, 0] == x
                np.testing.assert_allclose(loads[end].sum(axis=0), 0, atol=1e-12)
                np.testing.assert_allclose(np.cross(points[end], loads[end]).sum(axis=0),
                                           [0, 0, sign*E*KAPPA*L**4/12], atol=1e-14)
