from collections import Counter
from fractions import Fraction as Q
import unittest

from benchmarks.shoe_transport import transport
from benchmarks.shoe_work_shared import capacity


def piece(i, a=1, b=1, **kw):
    row = dict(piece=i, fraction=[0, 1], nodes=[0, 1, 2],
               bary=[[1, 0, 0], [0, 0, 0], [0, 0, 0]], status="within",
               source_bin=0, shoe_yz_m=[0, 0], shoe_J=1, platen_J=0,
               rate=[(0, 1, a, b)])
    return dict(row, **kw)


class Transport(unittest.TestCase):
    def test_hidden_competition(self):
        for a, b in ((0, 1), (1, 0)):
            left = [piece(0)]
            right = [piece(i, a, b, shoe_J=.5) for i in range(2)]
            for x, y in ((left, right), (right, left)):
                self.assertEqual(capacity(x, y, 0, 0)["shared_upper_J"], 1)
                self.assertEqual(transport(x, y, 0, 0)["matched_J"], [.5, 1])
                r = transport(x, y, 0, 0, subdivisions=2)
                self.assertEqual(r["matched_J"], [.75]*2)
                self.assertEqual(r["unmatched_lower_J"], [.25]*2)

    def test_rational_witness(self):
        witness = []
        out = transport([piece(0)], [piece(i, 0, 1) for i in range(3)], 0, 0,
                        subdivisions=3, witness=witness)
        self.assertLessEqual(out["matched_J"][0], Q(5, 6))
        self.assertGreaterEqual(out["matched_J"][1], Q(5, 6))
        self.assertEqual(out["unresolved_upper_J"], 0)
        rates = Counter()
        total = Q()
        for row in witness:
            x, y = map(Q, row["fraction"])
            p, q = map(Q, row["endpoint_J_per_fraction"])
            self.assertTrue(0 <= p <= x and 0 <= q <= y)
            rates[x, y, 0] += p
            rates[x, y, 1] += q
            total += (p+q)*(y-x)/2
        self.assertLessEqual(max(rates.values()), 1)
        self.assertEqual(total, Q(5, 6))

    def test_unresolved_material(self):
        x = [piece(0, bary=[[1, -1, 0], [0, 1, 0], [0, 0, 0]])]
        y = [piece(0)]
        self.assertEqual(transport(x, y, .005, 0)["matched_J"], [0, 1])
        self.assertEqual(transport(x, y, .005, 1)["matched_J"], [.5]*2)

    def test_two_body_budgets(self):
        x = [piece(1, shoe_J=.75, platen_J=.25)]
        y = [piece(1, shoe_J=.25, platen_J=.75)]
        self.assertEqual(transport(x, y, 0, 0)["matched_J"], [1, 1])
        r = transport(x, y, 0, 0, share=.5)
        self.assertEqual(r["matched_J"], [.5]*2)
        self.assertEqual(r["shoe_J"], [.25]*2)
        self.assertEqual(r["platen_J"], [.25]*2)
        for share in (0, 1):
            self.assertEqual(transport(x, y, 0, 0, share=share)["matched_J"], [.25]*2)
        for options in (dict(share=-.1), dict(subdivisions=0)):
            with self.assertRaises(ValueError):
                transport(x, y, 0, 0, **options)

    def test_whole_cap_multiple_slots(self):
        x = [piece(1, shoe_J=.5)]
        y = [piece(1), piece(2, source_bin=1)]
        for n in (1, 2, 3):
            r = transport(x, y, 0, 0, subdivisions=n)
            self.assertEqual(r["matched_J"], [.5]*2)
            self.assertEqual(r["unmatched_lower_J"], [0, 1.5])
