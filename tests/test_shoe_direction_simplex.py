from fractions import Fraction as Q
import unittest

from benchmarks.shoe_direction_simplex import vertices, classify


class DirectionSimplex(unittest.TestCase):
    def test_faces_and_lines(self):
        self.assertEqual(len(vertices([(0, 1)]*3)), 3)
        self.assertEqual(len(vertices([(0, Q(2, 3))]*3)), 6)
        self.assertEqual(len(vertices([(0, 0), (0, 1), (0, 1)])), 2)
        self.assertEqual(vertices([(1, 1), (1, 1), (-1, 0)]), {(1, 1, -1)})
        self.assertFalse(vertices([(0, .25)]*3))
        with self.assertRaises(ValueError):
            vertices([(1, 0)]*3)

    def check(self, center, time, width=(0, 0, 0)):
        return classify(dict(fraction=[0, 1]),
                        dict(bary=[[1, -1, 0], [0, 1, 0], [0, 0, 1]],
                             direction=dict(centre=center, radius=width, time=time)))

    def test_exact_sum(self):
        atom = (Q(2, 5), Q(2, 5), Q(1, 5))
        self.assertEqual(self.check(atom, [.5, .5]), "unresolved")
        self.assertEqual(self.check(tuple(map(float, atom)), [.5, .5]), "sum")
        self.assertEqual(self.check(tuple(map(float, atom)), [.5, .5], [2**-53]*3),
                         "unresolved")

    def test_coordinate(self):
        self.assertEqual(self.check([1, 0, 0], [1, 1]), "coordinate")

    def test_moment(self):
        # At positive mean time the quadratic third coordinate cannot vanish.
        self.assertEqual(self.check([Q(2, 3), Q(1, 3), 0], [Q(1, 3)]*2), "moment")
