from fractions import Fraction as Q
import unittest

from benchmarks.shoe_inherited import propagate
from benchmarks.shoe_source_balance import balance


def stroke(i, s, v, a=1., b=1.):
    return dict(leg=i, fraction=[0., 1.], initial_Pa=s, change_Pa=v, cap_Pa=[a, b])


class SourceBalance(unittest.TestCase):
    def test_radial_direction(self):
        # A radius sqrt(1+2^-52) rounds to one. Its unit direction
        # times the true radius gives exactly the recorded components.
        y = 2.**-26
        self.assertLess(1+Q(y)**2, (1+Q(1, 2**53))**2)
        self.assertGreater((1-Q(1, 2**54))**2+(Q(y)*(1-Q(1, 2**54)))**2, 1)
        rows = [stroke(0, [0., 0.], [2., 2*y]), stroke(1, [1., y], [1., 0.])]
        self.assertIsNone(list(propagate(rows))[-1][1])
        status, cells = list(propagate(rows, rounded_caps=True))[-1]
        self.assertEqual(status["status"], "slip")
        for (lo, hi), x in zip(cells, (1, y), strict=True):
            self.assertLessEqual(lo, x)
            self.assertGreaterEqual(hi, x)

    def test_projection_and_uncertain_zero(self):
        rows = [stroke(0, [0., 0.], [.75, 0.]), stroke(1, [.5, 0.], [.25, 0.], .5, 0.),
                stroke(2, [0., 0.], [0., 0.])]
        links = [r["status"] for r, _ in propagate(rows, rounded_caps=True)]
        self.assertEqual(links, ["start", "projected", "uncertain_zero"])
        with self.assertRaises(ValueError):
            list(propagate([dict(rows[0], cap_Pa=[-1., 1.])], rounded_caps=True))

    def test_per_leg_partition(self):
        records = [dict(piece=i, source_bin=i, shoe_J=.25, platen_J=.25) for i in range(2)]
        pulse = [dict(shoe_source_J=.25, platen_source_J=.25, storage_J=.5*(i+1)) for i in range(2)]
        last = dict(pieces=2, capacity_audit=dict(records=records), pulse_history=pulse,
                    work_J=1., storage_error_J=0.)
        result = balance(last, {0})
        self.assertEqual(result["marked_union_J"], [.5, .5])
        self.assertEqual(result["storage_minus_work_J"], [0., 0.])
        pulse[0]["shoe_source_J"] += 2.**-54
        pulse[1]["platen_source_J"] -= 2.**-54
        result = balance(last, {0})
        self.assertEqual(result["legs"][0]["shoe_source_minus_assigned_J"], [2.**-54]*2)
        self.assertEqual(result["legs"][1]["storage_change_minus_sources_J"], [2.**-54]*2)
        self.assertEqual(result["sources_minus_assigned_J"], [0., 0.])
        with self.assertRaises(ValueError):
            balance(last, {2})
        with self.assertRaises(ValueError):
            balance(dict(last, pieces=3), set())
