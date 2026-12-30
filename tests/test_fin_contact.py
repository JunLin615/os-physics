import cmath
import json
from math import pi
from pathlib import Path
import unittest

from os_physics import solve


def example():
    return json.loads((Path(__file__).parents[1]/"examples/fin_contact.json").read_text())


class Contact(unittest.TestCase):
    def test_recovery(self):
        # Independent real trigonometric forms of the wire admittance.
        from math import sqrt, sin, cos, sinh, cosh
        for f in (.001, .005, .1, 1., 20.):
            w = 2*pi*f
            y = sqrt(2*w*30)
            a = y/(2*(cosh(y)-cos(y)))
            line = complex(a*(sinh(y)+sin(y)), a*(sinh(y)-sin(y)))
            ratio = 1+.1*line+.4j*w
            for sign in (-1, 1):
                observed = ratio*cmath.exp(1j*w*sign*.0005)
                result = solve(dict(example(), frequency_Hz=f,
                                    ac_ratio=[observed.real, observed.imag, 1.e-8]))
                for key, value in [("contact_W_K", .01), ("bead_capacity_J_K", .004),
                                   ("lead_capacity_J_K", .03)]:
                    lo, hi = result[key]
                    self.assertLessEqual(lo, value)
                    self.assertGreaterEqual(hi, value)

    def test_identified(self):
        result = solve(example())
        self.assertEqual(result["status"], "outer_bounds")
        for key, val in [("bead_capacity_J_K", .004), ("lead_capacity_J_K", .03)]:
            lo, hi = result[key]
            self.assertTrue(.96*val < lo < val < hi < 1.04*val)

    def test_inconsistent_and_unresolved(self):
        for ratio, status in [([1.,1.], "inconsistent_dc"), ([1.,1.1], "unresolved_dc")]:
            self.assertEqual(solve(dict(example(), dc_ratio=ratio))["status"], status)
        for ac, status in [([1.,.1,0.], "inconsistent_wire"), ([1.2,-.1,0.], "inconsistent_bead")]:
            self.assertEqual(solve(dict(example(), ac_ratio=ac))["status"], status)

    def test_invalid(self):
        for bad in (dict(lead_W_K=[0,.01]), dict(dc_ratio=[2,1]),
                    dict(ac_ratio=[0,0,-1]), dict(relative_clock_s=-1)):
            with self.assertRaises(ValueError):
                solve(dict(example(), **bad))
