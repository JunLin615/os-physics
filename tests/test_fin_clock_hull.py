from fractions import Fraction as Q
from itertools import product
import unittest

import mpmath
import numpy as np

from benchmarks.fin_clock_hull import _relative, _trace, audited_hull
from benchmarks.fin_clock_material import compare


def fixture():
    probe = dict(span_m=[0., .01], capacity_J_K=.1, contact_W_K=.4, lead_W_K=.2)
    return dict(length_m=.01, axial_W_m_K=.003, side_W_m_K=2.,
                capacity_J_m_K=3., probes=[probe])


class FinHull(unittest.TestCase):
    def test_trace_at_dc_and_ac(self):
        mp = mpmath.mp.clone()
        mp.dps = 75
        rod = fixture()
        for f in (0., .5, 1e5):
            point, beads = _trace(rod, f)
            h, k, length = 2+2*mp.pi*f*3, mp.mpf(.003), mp.mpf(.01)
            exact = mp.coth(length*mp.sqrt(h/k))/mp.sqrt(h*k)
            self.assertGreaterEqual(mp.mpf(point.numerator)/point.denominator, exact)
            bead = 1/mp.mpf(.4)+min(exact, 1/(h*length))
            self.assertGreaterEqual(mp.mpf(beads[0].numerator)/beads[0].denominator, bead)

    def test_relative_column_error(self):
        for z, target in ((.1+3j, .2-1j), (1e-30+0j, 1+2j), (1j, 1j)):
            u, defect, gap = _relative(z, target)
            x, y, a, b = map(Q, (z.real, z.imag, u.real, u.imag))
            dx, dy = Q(target.real)-x, Q(target.imag)-y
            self.assertGreaterEqual(defect**2, (dx-x*a+y*b)**2+(dy-x*b-y*a)**2)
            self.assertGreaterEqual(gap**2, dx**2+dy**2)
            if z != target:
                self.assertGreater(defect, 0.)
        with self.assertRaises(ValueError):
            _relative(0j, 1j)

    def test_full_contact_interior(self):
        rod = fixture()
        signs = list(product((-1, 1), repeat=3))
        for e in (0., 1e-4):
            z, _, edge, rest, columns, tail = audited_hull(rod, .5, e, 6)
            for x in product((-1., 0., .3, 1.), repeat=3):
                weights = [np.prod((1+np.array(sign)*x)/2) for sign in signs]
                s = 1j*np.pi
                loss = .02*(1+x[2]*e)+.03*s*(1+x[1]*e)
                expected = .4/((.4+loss)*(.6+.1*s)-.16)
                self.assertLess(abs(expected-z[0]), edge[0]+rest[0])
                self.assertLess(abs(expected/z[0]-1-columns[0]@weights), tail[0])
        with self.assertRaises(ValueError):
            compare(audit_hull=True)
