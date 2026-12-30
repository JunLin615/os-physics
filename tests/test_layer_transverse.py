from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.layer_paired_work import loads
from benchmarks.layer_shared_axial import system
from benchmarks.layer_spatial import model_for
from benchmarks.layer_transverse import transfer


def affine(corner):
    _, grid = model_for(2, 8, True, corner=corner)
    x = np.array(grid["nodes_m"])
    faces = dict(enumerate(grid["faces"]["x-"]))
    solid = dict(stress_points={f"{i}-{k}": dict(stress_Pa=[1+x[k, 1]+x[k, 2]])
                                for i, ids in faces.items() for k in ids},
                 reaction_N=x.tolist(), mid_edges=[], mid_reaction_N=[])
    return x, faces, solid


class Transverse(unittest.TestCase):
    def test_identity(self):
        x, faces, solid = affine(False)
        solid["mid_edges"] = [next(ids[:2] for ids in faces.values() if min(x[ids, 2]) >= .0075)]
        solid["mid_reaction_N"] = [[3., 0., 0.]]
        solid["reaction_N"][np.argmax(x[:, 2])][0] = -2.
        expected = system(x, faces, *loads(x, faces, solid))
        actual, defect = transfer(x, faces, solid)
        self.assertEqual(defect, 0)
        for a, b in zip(expected, actual):
            np.testing.assert_array_equal(a, b)

    def test_refined_linear(self):
        x, faces, solid = affine(True)
        for i, ids in faces.items():
            for k in ids:
                solid["stress_points"][f"{i}-{k}"]["stress_Pa"] = [x[k, 2]]
        (_, matrix, cost), defect = transfer(x, faces, solid)
        np.testing.assert_array_equal(cost, 9*(Q(.01)*matrix[0]-(Q(.01)-Q(.0075))*matrix[2]))
        self.assertLess(float(defect), 1e-16)

    def test_material_partition(self):
        for d in (-10, 10):
            model, grid = model_for(6, 8, True, corner=True, interface_um=d, clamp_splits=1)
            cells = np.array(grid["nodes_m"])[grid["tetrahedra"], 0]
            p = .02*(.5+d/20000)
            self.assertEqual(len(model["stress_points"]), 10*10*24)
            self.assertFalse(((cells.min(1) < p) & (cells.max(1) > p)).any())
            np.testing.assert_array_equal(model["mechanics"]["material_ids"], cells.max(1) > p)
