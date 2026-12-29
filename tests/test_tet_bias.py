import unittest
import numpy as np
from benchmarks.tet_bias import reflect, tilt
from benchmarks.spatial_budget import plate


class Reflection(unittest.TestCase):
    def test_symmetry_and_handedness(self):
        case = plate(2, {})
        a = case["structure"]
        b = reflect(a,2)
        self.assertEqual(reflect(b,2),a)
        nodes = np.array(a["nodes_m"])
        cells = nodes[b["tetrahedra"]]
        self.assertTrue(np.all(np.linalg.det(cells[:,1:]-cells[:,:1]) > 0))
        mid = np.array(case["observe"]) + 45
        t = 300 + 1e7*nodes[:,0]
        for order in (1,2):
            values = [tilt(dict(s,order=order),mid,t) for s in (a,b)]
            self.assertLess(abs(sum(values)), 1e-12)

    def test_symmetric_mesh(self):
        from os_physics import solve
        case = plate(2, {})
        mesh = solve(dict(kind="mesh", shape=[8,4,2], size_m=[1.6e-6,4e-7,2e-7],
                          frame="bench", mirror_axes="z"))
        a = dict(case["structure"], tetrahedra=mesh["tetrahedra"])
        t = 300 + 1e7*np.array(a["nodes_m"])[:,0]
        mid = np.array(case["observe"]) + 45
        for order in (1,2):
            self.assertLess(abs(tilt(dict(a,order=order),mid,t)), 1e-12)
