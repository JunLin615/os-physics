import unittest

import numpy as np

from benchmarks.shoe_strip_rebalance import compare
from benchmarks.shoe_strip_roundtrip import _compress
from os_physics import mesh


class Layers(unittest.TestCase):
    def test_affine_trace(self):
        grid = mesh.solve([6, 2, 2], [.02, .01, .01], "shoe")
        x = np.array(grid["nodes_m"])
        yz = x[grid["node_sets"]["x+"], 1:]
        rise = x @ [1., 2., -3.]
        row = dict(rise_K=rise, yz_m=yz, trial_Pa=yz, signed_Pa=yz[:, 0], energy_J=.01)
        back, = _compress([row], grid, 1, True)
        for key in ("rise_K", "signed_Pa", "trial_Pa"):
            np.testing.assert_allclose(back[key], row[key], rtol=0., atol=1e-16)
        self.assertLess(abs(back["coarse_defect_J"]), 1e-16)

    def test_compatible_depth(self):
        for depth in (0, True, 3):
            with self.assertRaises(ValueError):
                compare(depth=depth)
        result = compare(depth=4, fixed=True)
        for case in ("averaged", "projected"):
            self.assertLess(abs(result[case]["remap_defect_J"]), 1e-18)
            np.testing.assert_allclose(result[case]["force_N"], result["original"]["force_N"],
                                       atol=1e-11, rtol=0.)
