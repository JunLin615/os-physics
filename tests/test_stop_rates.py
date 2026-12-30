from itertools import product
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve, stop_bounds


class StopRates(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/stop_bounds.json").read_text())
        self.x = np.array([0., 1., 0., .5, .5, 0.])

    def test_force_increase_during_energy_release(self):
        path = Path(__file__).parents[1]/"examples/stop_rates.json"
        rates = solve(json.loads(path.read_text()))["rates"]
        np.testing.assert_allclose(rates["compression_N_s"], 16.875)
        np.testing.assert_allclose(rates["stored_power_W"], -4.5703125e-6)

    def test_hidden_disk(self):
        for sign in (-1., 1.):
            v = (sign+self.x-.3)*1.e-5
            rates = solve(dict(self.case, velocity_m_s=v.tolist()))["rates"]
            for key, exact in (("compression_N_s", sign*10*np.pi),
                               ("stored_power_W", sign*5.e-8*np.pi)):
                lo, hi = rates[key]
                self.assertLess(lo, exact)
                self.assertGreater(hi, exact)
                self.assertLess(hi-lo, .01*abs(exact))

    def test_right_derivative(self):
        velocity = self.x-.25
        rates = stop_bounds.solve(.5, np.zeros(6), 2., velocity_m_s=velocity)["rates"]
        np.testing.assert_allclose(rates["compression_N_s"], .75**3/3)
        np.testing.assert_array_equal(rates["stored_power_W"], [0., 0.])
        # Touching is attainable at the upper envelope even though the
        # nominal triangle is detached.
        rates = stop_bounds.solve(.5, [-.1]*6, 2., gap_error_m=.1, velocity_m_s=[1.]*6)["rates"]
        np.testing.assert_allclose(rates["compression_N_s"], [0., 1.])
        np.testing.assert_array_equal(rates["stored_power_W"], [0., 0.])

    def test_two_uncertain_fields(self):
        p, v = self.x-.25, self.x-.7
        rates = stop_bounds.solve(.5, p, 2., gap_error_m=.03, node_error_m=[.01]*6,
                                  velocity_m_s=v, velocity_error_m_s=[.02]*6)["rates"]
        for d, e, f in product((1., -1.), repeat=3):
            a = .25+d*.03+e*.01
            b = .7+f*.02
            # Triangle slice weight 2(1-x), pressure proportional to x-a.
            r = 1.-a
            for key, target in (("compression_N_s", r**2*(a-b)+r**3/3),
                                ("stored_power_W", r**3*(a-b)/3+r**4/6)):
                lo, hi = rates[key]
                self.assertLess(lo, target)
                self.assertGreater(hi, target)

    def test_errors(self):
        for options in (dict(velocity_m_s=[1.]), dict(velocity_m_s=[np.nan]*6),
                        dict(velocity_error_m_s=[1.]*6),
                        dict(velocity_m_s=self.x, velocity_error_m_s=[-.1]*6)):
            with self.assertRaises(ValueError):
                stop_bounds.solve(.5, self.x, 2., **options)
