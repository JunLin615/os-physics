import unittest

import numpy as np

from benchmarks.shoe_strip_graded import _weights, compare
from os_physics import mesh


class Graded(unittest.TestCase):
    def test_chart(self):
        g = mesh.solve([1, 3, 3], [.02, .01, .01], "bench")
        nodes = g["node_sets"]["x+"]
        xyz = np.array(g["nodes_m"])
        for f in g["faces"]["x+"]:
            for w in ([.2, .3, .5], [0., 0., 1.]):
                yz = w @ xyz[f, 1:]
                ids, weights = _weights(yz, 3)
                np.testing.assert_allclose(weights @ xyz[np.array(nodes)[ids], 1:], yz, atol=1e-17)
                if min(w) > 0:
                    self.assertEqual(set(np.array(nodes)[ids]), set(f))
                    self.assertAlmostEqual(sum(weights), 1.)

    def test_paths(self):
        a = compare(True, bins=2, depths=(2, 4))
        b = compare(True, bins=2, depths=(2,), refinement=2)
        c = compare(False, bins=2, depths=(2,))
        np.testing.assert_allclose(a["stage_J"], b["stage_J"], rtol=1e-13, atol=0.)
        self.assertEqual(a["stage_J"][0], 0.)
        self.assertGreater(c["stage_J"][0], 0.)
        for r in (a, b, c):
            for item in r["cases"]:
                self.assertLess(abs(item["balance_defect_J"]), 1e-19)
                self.assertGreater(item["bath_J"], 0.)
        with self.assertRaises(ValueError):
            compare(True, bins=1)
