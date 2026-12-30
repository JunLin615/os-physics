import cmath
import itertools
import json
from math import cosh, sinh, sqrt, pi
from pathlib import Path
import unittest

from os_physics import solve


def example(model):
    return json.loads((Path(__file__).parents[1]/f"examples/fin_{model}.json").read_text())


class Wire(unittest.TestCase):
    def test_point_contact_green(self):
        k, L, m = .00012, .15, sqrt(.4/.00012)

        def green(x, y):
            return cosh(m*min(x,y))*cosh(m*(L-max(x,y)))/(k*m*sinh(m*L))

        def simulate(b):
            x, y = .007, .014
            bead = .1*green(x,0)/(1+b*(green(x,x)+100))
            remote = .1*green(y,0)-b*bead*green(y,x)
            return dict(lead_W_K=b, bead_K=[bead,0,0], remote_K=[remote,0,0])

        for target in (.002, 0., .004):
            result = solve(dict(kind="fin_wire", frequency_Hz=0., first=simulate(.001),
                                second=simulate(.003), target_W_K=target))
            for key in ("bead_K", "remote_K"):
                self.assertAlmostEqual(result[key][0], simulate(target)[key][0], places=12)

    def test_finite_width_third(self):
        a = example("impedance")
        a["probes"][0]["lead_W_K"] = .002
        z = solve(a)
        result = solve(example("wire"))
        for i,key in enumerate(("bead_K", "remote_K"), 2):
            y = .1*complex(z["real_K_W"][1][i][0], z["imag_K_W"][1][i][0])
            r, s, radius = result[key]
            self.assertLess(abs(y-complex(r,s)), radius)
            self.assertLess(radius, .00026)

    def test_timing_and_reading_disks(self):
        a = example("wire")
        a["target_W_K"] = 0.
        result = solve(a)
        for signs in itertools.product((-1, 1), repeat=6):
            values = []
            for name, sign in zip(("first","second"), signs):
                for key in ("bead_K", "remote_K"):
                    x, y, r = a[name][key]
                    phase = 2*pi*.005*.002*sign
                    values.append((complex(x,y)+1j*r*signs[len(values)+2])*cmath.exp(1j*phase))
            A, X, B, Y = values
            bead = 1/(1.5/A-.5/B)
            for key, exact in (("bead_K", bead), ("remote_K", bead*(1.5*X/A-.5*Y/B))):
                x,y,r = result[key]
                self.assertLess(abs(exact-complex(x,y)), r)

    def test_unresolved(self):
        a = example("wire")
        a["first"]["timing_radius_s"] = 100.
        self.assertFalse(solve(a)["resolved"])
        a["second"]["lead_W_K"] = .001
        with self.assertRaises(ValueError):
            solve(a)
