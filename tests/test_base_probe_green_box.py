from fractions import Fraction as Q
import unittest

from mpmath import mp

from benchmarks.base_probe_green_box import component, exponential, study
from benchmarks.base_probe_wave_drag import ACCEL, DRAG, EDGES, INITIAL, TAU, TIMES


class GreenCheck(unittest.TestCase):
    def test_exponential(self):
        ctx = mp.clone()
        ctx.dps = 75
        for x in [Q(0), Q(1, 3), Q(31), Q(64)]:
            c, r = exponential(x)
            expected = ctx.exp(-ctx.mpf(x.numerator)/x.denominator)
            self.assertLessEqual(abs(expected-ctx.mpf(c.numerator)/c.denominator),
                                 ctx.mpf(r.numerator)/r.denominator)
        self.assertLess(study()["difference_nm"], 1.e-9)

    def test_after_first_front(self):
        # Independent high precision quadrature of the original nested integral.
        ctx = mp.clone()
        ctx.dps = 50
        x, w = ctx.gauss_quadrature(32, "legendre")
        nodes = [((a+1)/2, b/2) for a, b in zip(x, w, strict=True)]
        tau = ctx.mpf(float(TAU[0]))
        d = ctx.mpf(float(DRAG))
        delay = ctx.mpf(3)/25/ctx.sqrt(1920)
        def integrate(f, a, b):
            return (b-a)*sum(weight*f(a+u*(b-a)) for u, weight in nodes)

        def response(edge):
            area = float(INITIAL[0])*tau*(1-ctx.exp(-edge/tau))
            rate = ctx.mpf(0)
            for j, t0 in enumerate(TIMES[:-1]):
                h = edge-float(t0)
                if h <= 0:
                    break
                slope = ((ctx.mpf(float(ACCEL[0, j+1]))-float(ACCEL[0, j])) /
                         (ctx.mpf(float(TIMES[j+1]))-float(t0)))
                def ramp(t):
                    z = h-t
                    return z*z/2-tau*z-tau*tau*ctx.expm1(-z/tau)

                term = integrate(lambda t: ramp(t)*(1-ctx.exp(-d*t))/d, 0, h)
                if h > delay:
                    def echo(t):
                        radial = integrate(lambda s: ctx.besseli(0, d/2*ctx.sqrt(t*t-s*s)), delay, t)
                        return ramp(t)*ctx.exp(-d*t/2)*radial
                    term -= 2*integrate(echo, delay, h)
                area -= (slope-rate)*term
                rate = slope
            return area

        a, b = [ctx.mpf(float(t)) for t in EDGES[-2:]]
        expected = (response(b)-response(a))/(b-a)
        center, radius = component(0)[-1]
        self.assertLess(abs(expected-ctx.mpf(center.numerator)/center.denominator),
                        ctx.mpf(radius.numerator)/radius.denominator)
