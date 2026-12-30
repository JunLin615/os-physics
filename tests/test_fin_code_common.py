from fractions import Fraction as F
from itertools import product
import unittest

from benchmarks.fin_code_common import compatible, _choose


class SharedCorrection(unittest.TestCase):
    def test_simultaneous(self):
        self.assertFalse(compatible([(1,2,1), (1,3,-1)], F(1)))
        self.assertTrue(compatible([(1,2,1), (1,2,-1)], F(0)))
        self.assertFalse(compatible([(1,2,1), (2,3,-1), (2,3,1)], F(1,2)))

    def test_enumeration(self):
        for rate in (0,1,3,7):
            for a,b,c in product((-1,1),repeat=3):
                for x in (0,2,13,23):
                    for y in (0,3,21,24):
                        seq = [(1,0,a),(2,x,b),(4,y,c)]
                        possible = set(range(25))
                        last = 0
                        for j, residue, direction in seq:
                            for _ in range(j-1-last):
                                possible = {(i+k)%25 for i in possible for k in range(-rate,rate+1)}
                            possible = {(residue+direction*k)%25 for k in range(rate+1)
                                        for h in range(rate+1-k)
                                        if (residue-direction*h)%25 in possible}
                            last = j
                        self.assertEqual(compatible(seq,F(rate)), bool(possible))

    def test_select_path(self):
        paths = [[(3,4,[1],{(1,0,1)})],
                 [(3,4,[1],{(1,1,1)}), (3,4,[2],{(2,0,-1)})]]
        self.assertEqual(_choose(paths, F(7,2), F(1)), [[1],[2]])
        self.assertIsNone(_choose(paths, F(3), F(1)))
