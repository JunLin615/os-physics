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
