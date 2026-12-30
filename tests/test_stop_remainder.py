import json
from pathlib import Path
import unittest

import numpy as np
from scipy.integrate import quad

from os_physics import solve
from os_physics.stop_motion import _remainder


class Remainder(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/stop_motion.json").read_text())

    def test_derivative_kernel(self):
        # Independent quadrature on the derivative of the interpolated
        # truncated power (t-r)_+^3/6.
        for x in (0., .12, .333, .41, .5, .6, .89, 1.):
            def kernel(r):
                return (max(0., x-r)**2/2-x*(1-x)*(1-r)**3-(3*x*x-2*x)*(1-r)**2/2)
            area = quad(lambda r: abs(kernel(r)), 0., 1., points=[x], epsabs=1.e-14, epsrel=1.e-12)[0]
            p, v = _remainder(x, x, 2.)
            self.assertAlmostEqual(v, 8.*area, places=12)
            self.assertAlmostEqual(p, 16.*(x*(1-x))**2/24.)
            for a, b in ((0., 1.), (max(0., x-.04), min(1., x+.03))):
                upper = _remainder(a, b, 2.)
                self.assertGreaterEqual(upper[0], p)
                self.assertGreaterEqual(upper[1], v)

    def test_quartics_with_identical_knots(self):
        # Add ±t²(1-t)² µm, retaining both values and slopes.
        out = solve(dict(self.case, fourth_derivative_m_s4=[[24.e-6]*6]))
        self.assertEqual(out["impulse_N_s"][0], 0.)
        self.assertEqual(out["mean_active_m2"][0], 0.)
        # Positive branch hits at y=t(1-t), y²+y−3/16=0.
        y = (np.sqrt(1.75)-1.)/2
        radius = np.sqrt(.25-y)
        impulse = 50.*quad(lambda x: (.25-x*x)+(.25-x*x)**2-.1875, -radius, radius)[0]
        self.assertGreater(impulse, solve(self.case)["impulse_N_s"][1])
        self.assertGreater(out["impulse_N_s"][1], impulse)
        self.assertGreater(out["mean_advancing_m2"][1], radius*5.e-5)
        self.assertEqual(out["stored_change_J"], [0., 0.])

    def test_zero_limit_and_invalid(self):
        out = solve(dict(self.case, fourth_derivative_m_s4=[[0.]*6]))
        out.pop("fourth_derivative_m_s4")
        self.assertEqual(out, solve(self.case))
        for values in ([[1.]*5], [[-1.]*6], [[1.]*6]*2):
            with self.assertRaises(ValueError):
                solve(dict(self.case, fourth_derivative_m_s4=values))
