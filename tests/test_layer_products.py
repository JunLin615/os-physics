from fractions import Fraction as Q
import unittest

from benchmarks.layer_products import mixed
from benchmarks.layer_rational import grids
from os_physics import mesh


class Products(unittest.TestCase):
    def test_identical(self):
        box = mesh.solve([1, 1, 1], [1., 1., 1.], "unit")
        expected = {}
        for cell in box["tetrahedra"]:
            for i in cell:
                for j in cell:
                    expected[i, j] = expected.get((i, j), 0)+Q(1+int(i == j), 120)
        self.assertEqual(mixed(box, box), expected)

    def test_reversed_pair(self):
        _, a, b = next(grids())
        forward = mixed(a, b)
        self.assertEqual(len(forward), 120)
        self.assertEqual(forward, {(i, j): x for (j, i), x in mixed(b, a).items()})
        x = [Q(p[0]) for p in a["nodes_m"]]
        y = [Q(p[0]) for p in b["nodes_m"]]
        product = sum(v*y[i]*x[j] for (i, j), v in forward.items())
        self.assertEqual(product, Q(.02)**3*Q(.01)**2/3)

    def test_frame(self):
        _, a, b = next(grids())
        with self.assertRaises(ValueError):
            mixed(a, dict(b, frame="different"))
