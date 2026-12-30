import itertools
import math
import unittest
from fractions import Fraction as Q

from benchmarks.shoe_chain_heat import conflicts, cover, _budget, _loss
from benchmarks.shoe_continuity import check


def stroke(i, change):
    return dict(initial_Pa=[1., 0.], change_Pa=[change, 0.], cap_Pa=[2., 2.],
                leg=i, fraction=[0., 1.], stiffness_Pa_m=2.)


class ChainHeat(unittest.TestCase):
    def test_shared_midpoint(self):
        rows = [stroke(i, .75*math.ulp(1.)) for i in range(3)]
        self.assertEqual(check(*rows[:2]), "overlap_stick")
        self.assertEqual(check(*rows[1:]), "overlap_stick")
        self.assertEqual(list(conflicts(rows)), [
            dict(first=0, last=2, reason="components", local="overlap_stick")])
        rows[2]["fraction"][0] = .1
        self.assertEqual(list(conflicts(rows)), [])

    def test_minimal_ranges(self):
        rows = [stroke(i, 1.) for i in range(4)]
        for row in rows:
            row["cap_Pa"] = [4., 4.]
        self.assertEqual([(r["first"], r["last"]) for r in conflicts(rows)],
                         [(2, 3), (1, 2), (0, 1)])

    def test_cover(self):
        pairs = [(0, 1), (1, 2)]
        self.assertEqual(cover(pairs, [1, 3, 1]), (2, (0, 2)))
        self.assertEqual(cover(pairs, [2, 3, 2]), (3, (1,)))
        self.assertEqual(cover([], []), (0, ()))
        with self.assertRaises(ValueError):
            cover(pairs, [-1, 2, 3])

    def test_against_subsets(self):
        weights = [Q(1, 3), Q(2, 7), Q(1, 9), Q(1, 10), Q(3, 4)]
        for windows in itertools.combinations(itertools.combinations_with_replacement(range(5), 2), 3):
            truth = min(sum(w for w, use in zip(weights, keep) if use)
                        for keep in itertools.product([0, 1], repeat=5)
                        if all(any(keep[a:b+1]) for a, b in windows))
            value, selected = cover(windows, weights)
            self.assertEqual(value, truth)
            self.assertTrue(all(any(a <= i <= b for i in selected) for a, b in windows))

    def test_scalar_heat(self):
        r = stroke(0, 2.)
        self.assertAlmostEqual(_loss(r), 1.)
        self.assertEqual(_budget(Q(1))["total_J"], [1., 1.])
        r.update(initial_Pa=[0., 0.], cap_Pa=[0., 1.])
        self.assertEqual(_loss(r), .25)
        r.update(initial_Pa=[1., 0.], cap_Pa=[1., 0.], change_Pa=[0., 0.])
        self.assertEqual(_loss(r), .25)
