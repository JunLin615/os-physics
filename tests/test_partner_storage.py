from fractions import Fraction as Q
import math
import unittest
from unittest.mock import patch

import mpmath as mp
import numpy as np

from benchmarks.shoe_partner_storage import audit, defects, upward


class Storage(unittest.TestCase):
    def test_signed_modal_sum(self):
        rates = np.array([-13.,-.5,0.,2.**-50])
        u = np.array([[1.,-2.,.3,.1],[0.,0.,1.,0.]])
        m = np.zeros((10,4))
        m[4] = [.2,.1,1.,7.]
        m[9] = [-1.,.4,1.,.8]
        offset,drift = defects((rates,u,m))
        self.assertEqual(offset[1,0],0)
        self.assertEqual(drift[1,1],0)
        with mp.workdps(70):
            for i in range(2):
                for j in range(2):
                    c = [mp.mpf(x)*mp.mpf(y) for x,y in zip(u[i],m[5*j+4])]
                    d = offset[i,j]
                    base = mp.mpf(d.numerator)/d.denominator
                    self.assertEqual(sum(c)-1,base)
                    for step in range(33):
                        value = sum(a*mp.exp(mp.mpf(b)*step/32) for a,b in zip(c,rates))
                        self.assertLessEqual(abs(value-1-base),upward(drift[i,j]))

    def test_work_once_per_leg(self):
        def state(*gains):
            modal = np.zeros((len(gains)*5,1))
            modal[4::5,0] = gains
            return np.zeros(1),np.ones((2,1)),modal
        # Leg 1's work can land in either substep, not both.
        bank = [[state(2,4),state(3,2)],[state(1),state(-1)]]
        with patch("benchmarks.shoe_partner_storage.responses",return_value=bank):
            out = audit([{}, {}, {}],(1,1,2),[5.,7.])
        self.assertEqual(out["storage_defect_upper_J"],[10.,29.])

    def test_rounding_and_growth(self):
        self.assertEqual(upward(Q(1,3)),math.nextafter(1/3,math.inf))
        self.assertEqual(upward(Q(1,2)),.5)
        with self.assertRaises(ValueError):
            defects((np.ones(1),np.ones((1,1)),np.ones((5,1))))

    def test_invalid_grid_or_energy(self):
        for grid, work in (((1,1,0),[1.]),((1,1,1),[-1.]),((1,1,1),[])):
            with self.assertRaises(ValueError):
                audit([{},{}],grid,work)
