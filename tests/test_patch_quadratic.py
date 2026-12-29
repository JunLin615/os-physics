import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.patch_motion import strain


class Quadratic(unittest.TestCase):
    def setUp(self):
        data = json.loads((Path(__file__).resolve().parents[1]/"studies/patch_strain.json").read_text())
        edges = [[0,1],[2,1],[2,0],[3,2],[0,3]]
        nodes = np.array(data["surface"]["nodes_m"])
        def history(x):
            u = np.zeros_like(x, dtype=float)
            u[:, 0] = 1e-6*x[:, 0]**2
            return [np.zeros_like(u), u]
        data.update(mid_edges=edges, mid_displacement_m=history(nodes[edges].mean(axis=1)),
                    displacement_m=history(nodes))
        self.data = data

    def test_weighted_gradient(self):
        r = strain(**self.data)
        # Under density 2x the first two moments of x are 2/3 and 1/2.
        self.assertAlmostEqual(r["strain"][-1]*1e6, 4/3)
        self.assertAlmostEqual(r["spatial_std"][-1]*1e6, np.sqrt(2)/3)
        self.assertAlmostEqual(np.dot(r["fractions"], r["local_strain"][-1])*1e6, 4/3)

    def test_half_width_and_clock(self):
        for p in self.data["patch"]["nodes_m"]:
            p[0] /= 2
        r = strain(**self.data, clock_pairs_s=[[0,0],[.5,.75],[1,1]])
        self.assertAlmostEqual(r["mean_strain"]*1e6, .25)

    def test_edge_identity(self):
        for pair in ([1,0],[1,3]):
            self.data["mid_edges"][-1] = pair
            with self.assertRaises(ValueError):
                strain(**self.data)
