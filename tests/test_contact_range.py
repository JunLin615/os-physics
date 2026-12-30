from fractions import Fraction as Q
import unittest

from os_physics.contact_range import contact_range


class ContactRange(unittest.TestCase):
    def test_hidden_interior(self):
        self.assertEqual(contact_range([-3]*3+[-1]*3, 0), (-3, Q(-1, 3)))
        self.assertEqual(contact_range([-3]*3+[-Q(3, 5)]*3, 0), (-3, Q(1, 5)))

    def test_stationary_line_and_offset(self):
        # (x-1/4)^2, line of minima including a non-nodal edge point.
        self.assertEqual(contact_range([1, 9, 1, 1, 1, 1], 2), (-2, 7))

    def test_independent_errors(self):
        self.assertEqual(contact_range([2]*6, 2, node_error_m=1, gap_error_m=1),
                         (-Q(8, 3), Q(8, 3)))
        self.assertEqual(contact_range([0]*6, 0, node_error_m=[0, 0, 0, 0, 1, 0]),
                         (-1, 1))

    def test_all_error_corners(self):
        from itertools import product
        nominal = [3, -1, 5, -2, -1, 3]
        errors = [1, 2, 3, 4, 5, 6]
        brute = [contact_range([v+s*e for v, s, e in zip(nominal, signs, errors)], 3)
                 for signs in product((-1, 1), repeat=6)]
        self.assertEqual(contact_range(nominal, 3, node_error_m=errors),
                         (min(a for a, b in brute), max(b for a, b in brute)))

    def test_invalid(self):
        for e in (-1, [0]*5):
            with self.assertRaises(ValueError):
                contact_range([1]*6, 0, node_error_m=e)

    def test_budget_can_remove_a_decision(self):
        from benchmarks.replay_gap_range import audit
        self.assertEqual(audit(10000)["coupled"]["state"], "open")
        self.assertEqual(audit(10000, gap_error_m=1.e-17)["coupled"]["state"], "unresolved")
