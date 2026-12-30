import unittest

import numpy as np

from benchmarks.shoe_strip_graded import _weights, compare
from benchmarks.shoe_strip_factor import _strip
from os_physics import mesh


class StripKnots(unittest.TestCase):
    def test_affine_average(self):
        f = np.array([0., .01, .13, .5, 1.])
        g = mesh.solve([1, 4, 4], [.02, .01, .01], "bench", axis_fractions={"y": f, "z": f})
        ids = g["node_sets"]["x+"]
        xyz = np.array(g["nodes_m"])
        yz = xyz[ids, 1:]
        row = dict(yz_m=yz, rise_K=xyz @ [0., 2., -1.], nodes=ids,
                   local_faces=np.searchsorted(ids, g["faces"]["x+"]))
        for width in (.00005, .001, .005, .01):
            self.assertAlmostEqual(_strip(row, width), width-.005, delta=1e-16)
        for face in row["local_faces"]:
            point = [.1, .5, .4] @ yz[face]
            nodes, weights = _weights(point, 4, f)
            self.assertEqual(set(nodes), set(face))
            np.testing.assert_allclose(weights @ yz[nodes], point, atol=1e-17)

    def test_replay(self):
        for f in ([0., 1.], [0., 0., 1.], [0., .2, .5]):
            with self.assertRaises(ValueError):
                compare(True, refinement=2, fractions=f)
        r = compare(False, refinement=2, fractions=[0., .1, 1.], depths=(2,), bins=2)
        self.assertLess(abs(r["cases"][0]["balance_defect_J"]), 1e-19)
