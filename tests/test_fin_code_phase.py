from fractions import Fraction as F
from itertools import product
import unittest

from benchmarks.fin_code_phase import schedule


class CodePhase(unittest.TestCase):
    def test_integer_lattice(self):
        # With integer step all interval endpoints are integral. Enumerate
        # every allowed correction residue and all increments explicitly.
        for step in (0,1,2,5,7):
            def update(start, a, b):
                out = set()
                for x in start:
                    for shift in range(-step,step+1):
                        y = x+shift
                        lo = max(32*a-x,32*b-y)-16
                        hi = min(32*a-x,32*b-y)+16
                        if 25*(hi//25) >= lo:
                            out.add(y%25)
                return out
            for direction, second, change in product((-1,1), range(25), (-1,1)):
                first = update(range(25), 0, direction)
                start = {(x+s)%25 for x in first for s in range(-step,step+1)}
                expected = bool(update(start, second, second+change))
                result = schedule([0,direction,second,second+change], [1,3], F(step))
                self.assertEqual(result is not None,expected)

    def test_endpoint_orientation(self):
        self.assertIsNone(schedule([0,1,1,2], [1,3], F(2)))
        self.assertIsNotNone(schedule([0,1,1,2], [1,3], F(7,3)))
        self.assertIsNone(schedule([0,1,2,1], [1,3], F(7,3)))
        self.assertIsNotNone(schedule([0,1,2,1], [1,3], F(7,2)))
        self.assertEqual(schedule([2,2], [1], F(0)), [])
        with self.assertRaises(ValueError):
            schedule([1,1,1], [1,2], F(1))
