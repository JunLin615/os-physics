from fractions import Fraction as Q
from itertools import product
import unittest

import mpmath as mp

from os_physics.pulse_reference import pair_reference


class PairReference(unittest.TestCase):
    def test_two_windows(self):
        # C=2, bath=1, link=1.5. Difference decays at 2/s, sum at 0.5/s.
        with mp.workdps(100):
            def response(rate,delay,edges):
                windows = [(0,.125),(.375,.5)] if edges else [(.125,.375)]
                return 4*sum(mp.quad(lambda s:mp.exp(rate*(s+delay-1)),w) for w in windows)

            for shared in (False,True):
                result = pair_reference(2,1,1.5,1,[.25,.75],[[2,0],[0,3]],
                                        [[0,.5],[.5,1]],[4,4],shared=shared)
                samples = []
                for a,b in product((False,True),repeat=2):
                    if shared and a != b:
                        continue
                    end = response(2,0,a)-1.5*response(2,.5,b)
                    stored = 2*response(.5,0,a)+3*response(.5,.5,b)
                    samples.append((end,(-1-2*end)/4,stored))
                for row,values in zip(result.values(),zip(*samples),strict=True):
                    for key,v in (("minimum",min(values)),("maximum",max(values))):
                        low,high = row[key]
                        self.assertLessEqual(mp.mpf(low.numerator)/low.denominator,v)
                        self.assertGreaterEqual(mp.mpf(high.numerator)/high.denominator,v)
                        self.assertLess(high-low,Q(1,10**60))

    def test_conservation_and_cancellation(self):
        args = (1,0,3,1,[.5,.5],[[1,0],[0,1]],[[0,1]]*2,[2,2])
        result = pair_reference(*args,shared=True)
        self.assertEqual(result["stored_J"]["outward"],(2,2))
        for key in ("end_difference_K","integral_difference_K_s"):
            lo,hi = result[key]["outward"]
            self.assertLessEqual(lo,0)
            self.assertGreaterEqual(hi,0)
            self.assertLess(hi-lo,1e-60)
            self.assertGreater(pair_reference(*args)[key]["outward"][1],0)
        with self.assertRaisesRegex(ValueError,"identical"):
            pair_reference(*args[:-1],[2,4],shared=True)
        with self.assertRaises(ValueError):
            pair_reference(1,0,-1,*args[3:])
