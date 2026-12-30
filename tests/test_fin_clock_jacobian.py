import unittest

import mpmath
import numpy as np

from benchmarks.fin_clock_jacobian import Check


def fixture():
    gates = [[0., 1.], [3., 4.], [6., 7.]]
    return dict(frequency_Hz=.125, span=gates, bead=gates)


class ClockJacobian(unittest.TestCase):
    def test_periodic_plateau_and_all_derivatives(self):
        run = fixture()
        # The first bead window precedes the initial ramp entirely.
        run["bead"] = [[-6., -5.]]
        port = 1.-.5j
        control = Check(run, 0, 0, port)
        c = [.12, 20., .25]
        values, jac = control.filt.evaluate(c, np.zeros(3))[:2]
        bounds = control.errors(c)[0]
        mp = mpmath.mp.clone()
        mp.dps = 70
        s = 2j*mp.pi*run["frequency_Hz"]
        factor = 500*port/(1+s*.3)

        def response(delay, ppm):
            x, y = (t*(1+ppm/10**6)-delay for t in (-6, -5))
            return factor*(mp.exp(s*y)-mp.exp(s*x))/(s*(y-x))

        args = list(map(mp.mpf, c[:2]))
        exact = [response(*args), mp.diff(response, args, (1, 0)),
                 mp.diff(response, args, (0, 1)), 0]
        for value, true, bound in zip([values[0], *jac[0]], exact, bounds):
            self.assertLessEqual(abs(value-true), bound)
            self.assertLess(bound, 1e-8)

    def test_span_invariance_and_detect_wrong_area(self):
        control = Check(fixture(), 0, 1, 1.)
        c = [.12, 20., -.25]
        bounds = control.errors(c)
        self.assertTrue(np.all(bounds[:, 1:3] == 0.))
        self.assertLess(bounds.max(), 1e-8)
        control.filt.pieces[1].area[1, :] += 1.
        self.assertGreater(control.errors(c).max(), 1.)

    def test_domain(self):
        control = Check(fixture(), 0, 1, 1.)
        with self.assertRaises(ValueError):
            control.errors([.12, 20., 50.])
