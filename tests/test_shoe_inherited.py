from fractions import Fraction as Q
import unittest

from benchmarks.shoe_inherited import propagate


def stroke(leg, s, v, a, b):
    return dict(leg=leg, fraction=[0., 1.], initial_Pa=[s, 0.],
                change_Pa=[v, 0.], cap_Pa=[a, b])


class Inheritance(unittest.TestCase):
    def test_sliding_closing_projection_and_release(self):
        rows = [stroke(0, 0., 2., 0., 1.), stroke(1, .5, 2., .5, 1.),
                stroke(2, 1., -1., 1., 0.), stroke(3, 0., .25, .5, .5)]
        links, cells = zip(*propagate(rows))
        self.assertEqual([r["status"] for r in links], ["start", "closing", "slip", "zero"])
        self.assertLessEqual(cells[1][0][0], Q(1, 2))
        self.assertEqual(cells[1][0][1], Q(1, 2))
        self.assertEqual(cells[3][0], (Q(), Q()))

    def test_stick_projection_and_gap(self):
        rows = [stroke(0, .5, .25, 1., 1.), stroke(1, .25, .5, .25, 1.),
                stroke(3, -.5, 1., 1., 1.)]
        links = [r for r, _ in propagate(rows)]
        self.assertEqual([r["status"] for r in links], ["start", "projected", "start"])
        self.assertEqual(links[-1]["first"], 2)

    def test_conflict_and_restart(self):
        rows = [stroke(0, 0., .5, 1., 1.), stroke(1, .5, .25, 1., 1.),
                stroke(2, .25, 0., 1., 1.), stroke(3, .25, 0., 1., 1.)]
        links, cells = zip(*propagate(rows))
        self.assertEqual(links[2], dict(first=0, last=2, status="components"))
        self.assertIsNone(cells[2])
        self.assertEqual(links[3], dict(first=3, last=3, status="restart"))
