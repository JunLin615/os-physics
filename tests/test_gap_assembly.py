from fractions import Fraction as Q
from itertools import combinations
import unittest

from benchmarks.replay_gap_assembly import element, study


class ExactBulk(unittest.TestCase):
    def test_orientation_rigid_axial_and_shear(self):
        for sign in (1, -1):
            vertices = [(Q(sign), Q(0), Q(0)), (Q(0), Q(2), Q(0)), (Q(0), Q(0), Q(3))]
            k = element(tuple(vertices))
            vertices.insert(0, (Q(0),)*3)
            points = vertices+[(tuple((a+b)/2 for a, b in zip(p, q)))
                               for p, q in combinations(vertices, 2)]

            def loads(fn):
                u = [v for p in points for v in fn(*p)]
                f = [sum(a*b for a, b in zip(row, u)) for row in k]
                return f, sum(a*b for a, b in zip(f, u))

            self.assertEqual(loads(lambda x, y, z: (1-y, x, 2))[0], [0]*30)
            self.assertEqual(loads(lambda x, y, z: (x, 0, 0))[1], 70_000_000_000)
            self.assertEqual(loads(lambda x, y, z: (y, 0, 0))[1], 35_000_000_000)
            # u_x=x², mean square strain = 4 mean(x²) = 4/10.
            self.assertEqual(loads(lambda x, y, z: (x*x, 0, 0))[1], 28_000_000_000)

    def test_unsupported_geometry(self):
        with self.assertRaises(ValueError):
            study(3)
