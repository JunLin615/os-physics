import math
import unittest
from fractions import Fraction as Q

from benchmarks.shoe_cap_jump import compare


def pair(b, c, target):
    return (dict(initial_Pa=[0., 0.], change_Pa=[4., 0.], cap_Pa=[1., b], stiffness_Pa_m=2.),
            dict(initial_Pa=target, cap_Pa=[c, 1.], stiffness_Pa_m=2.))


class CapJump(unittest.TestCase):
    def test_downward(self):
        common, projected, loss = compare(*pair(2., 1., [1., 0.]))
        self.assertEqual((common, projected), ("disjoint", "overlap"))
        self.assertLess(loss[0], Q(3, 4))
        self.assertGreater(loss[1], Q(3, 4))
        self.assertEqual(compare(*pair(2., 1., [0., 1.]))[1], "excluded_components")

    def test_upward(self):
        self.assertEqual(compare(*pair(1., 2., [1., 0.])), ("disjoint", "overlap", [0, 0]))
        self.assertEqual(compare(*pair(1., 2., [2., 0.]))[1], "excluded_radius")

    def test_tie(self):
        x = math.nextafter(1., 2.)
        common, projected, loss = compare(*pair(x, 1., [1., 0.]))
        self.assertEqual((common, projected), ("overlap", "overlap"))
        self.assertEqual(loss[0], 0)
        self.assertGreater(loss[1], 0)

    def test_unsupported(self):
        with self.assertRaises(ValueError):
            compare(*pair(1., 1., [1., 0.]))
        p, q = pair(2., 1., [0., 0.])
        p["change_Pa"] = [.01, 0.]
        self.assertEqual(compare(p, q), ("disjoint", "stick", None))
