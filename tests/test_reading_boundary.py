import json
import sys
import unittest

from os_physics.project import _compare


def reading(a, b, limit):
    data = dict(fields=dict(x=a), readings=dict(x=dict(unit="m", absolute=limit)))
    return _compare(data, dict(x=b))["x"]


class Boundary(unittest.TestCase):
    def test_rounds_to_limit(self):
        for sign in (-1, 1):
            row = reading(-sign*2.**-54, sign*1., 1.)
            self.assertEqual(row["difference"], sign)
            self.assertFalse(row["within"])
            self.assertTrue(reading(0., sign*1., 1.)["within"])
            self.assertTrue(reading(sign*2.**-54, sign*1., 1.)["within"])

    def test_integer_does_not_disappear(self):
        row = reading(2**53 + 1, float(2**53), 0.)
        self.assertEqual(row["difference"], -1)
        self.assertFalse(row["within"])
        self.assertTrue(reading(10**400, 10**400+1, 1)["within"])

    def test_overflow_preserves_decision(self):
        x = sys.float_info.max
        row = reading(-x, x, x)
        self.assertFalse(row["within"])
        self.assertIsNone(row["difference"])
        json.dumps(row, allow_nan=False)
