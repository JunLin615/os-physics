from fractions import Fraction as Q
from itertools import product
import unittest

from os_physics.contact_range import contact_envelope, contact_moments


class ContactEnvelope(unittest.TestCase):
    def test_zero_error(self):
        v = [1, -2, 4, 0, -3, 1]
        self.assertEqual(contact_envelope(v, 2, depth=3), contact_moments(v, 2, depth=3))

    def test_vertex_error(self):
        # The integral of each vertex shape vanishes while fully closed.
        row = contact_envelope([1]*6, 0, depth=0, node_error_m=[1]+[0]*5)
        self.assertEqual(row["mean_m"], (1, 1))
        self.assertEqual(row["fraction"], (1, 1))

    def test_vertex_switch(self):
        # Either sign leaves 1/16 positive integral. The zero vertex
        # perturbation attains zero. A pointwise envelope gives 1/8.
        row = contact_envelope([0]*6, 0, depth=0, node_error_m=[1]+[0]*5)
        self.assertEqual(row["mean_m"], (0, Q(1, 16)))

    def test_gap_changes_coverage(self):
        trace = [1, 0, 0, Q(1, 2), Q(1, 2), 0]
        row = contact_envelope(trace, Q(1, 2), depth=2, gap_error_m=Q(1, 4))
        self.assertEqual(row["fraction"], (Q(1, 16), Q(9, 16)))
        self.assertEqual(row["mean_m"], (Q(1, 192), Q(27, 192)))

    def test_nodal_corners(self):
        values = [2, -1, 3, -2, 1, 0]
        radii = [1, 2, 1, 0, 1, 2]
        band = contact_envelope(values, 1, depth=2, node_error_m=radii, gap_error_m=1)
        for signs in product((-1, 1), repeat=6):
            trace = [x+s*r for x, s, r in zip(values, signs, radii)]
            for gap in (0, 2):
                row = contact_moments(trace, gap, depth=5)
                for key, (low, high) in band.items():
                    self.assertLessEqual(low, row[key][0])
                    self.assertGreaterEqual(high, row[key][1])
