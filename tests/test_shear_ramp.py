import math
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics.shear_ramp import advance, loss
from os_physics.surface_contact import _release


class ShearRamp(unittest.TestCase):
    def test_collinear(self):
        reverse = advance([1, 0], [-2, 0], 1, .5, 1)
        self.assertAlmostEqual(reverse["onset"], .8)
        self.assertAlmostEqual(reverse["loss_J_m2"], .275)
        self.assertAlmostEqual(advance([1, 0], [0, 0], 1, .5, 1)["loss_J_m2"], .375)
        self.assertIsNone(advance([1, 0], [-1, 0], 1, .5, 1)["onset"])
        with self.assertRaises(ValueError):
            advance([1, 0], [0, 1], 1, 0, 1)

    def test_transverse_constant_cap_and_fast_rotation(self):
        for turn in (.2, 10., 1e4):
            r = advance([1., 0.], [0., turn], 1., 1., 1.)
            self.assertAlmostEqual(r["loss_J_m2"], turn+math.log1p(math.exp(-2*turn))-math.log(2))
            self.assertAlmostEqual(r["shear_Pa"][1], math.tanh(turn))

    def test_tangent_and_reversal(self):
        # log(cosh(x)) rounds to zero for tiny x if evaluated directly.
        for x in (3e-8, 1e-6, 1e-4):
            r = advance([1., 0.], [0., x], 1., 1., 2.)
            self.assertAlmostEqual(r["slip_m"], x*x*(1-x*x/6)/4, delta=x*x*1e-14)
        r = advance([1., 0.], [-4., 0.], 1., 1., 4.)
        self.assertAlmostEqual(r["slip_m"], .5)
        for x in (.9, 1.1, 100.):
            # 3-4-5 triangle gives an initial outward cosine 0.6.
            r = advance([3., 4.], [5*x, 0.], 5., 5., 2.)
            exact = 2.5*math.log(.8*math.exp(x)+.2*math.exp(-x))
            self.assertAlmostEqual(r["slip_m"], exact, delta=1e-13)
            self.assertAlmostEqual(r["loss_J_m2"], 5*exact, delta=1e-12)

    def test_rounded_endpoint(self):
        c = 1e-9
        self.assertEqual(math.hypot(1., c), 1.)
        r = advance([1., 0.], [0., c], 1., 1., 2.)
        self.assertEqual(r["onset"], 0.)
        self.assertAlmostEqual(r["loss_J_m2"], c*c/4, delta=1e-32)
        radial = advance([1., 0.], [1e-18, 0.], 1., 1., 2.)
        self.assertAlmostEqual(radial["slip_m"], 5e-19, delta=1e-32)
        self.assertIsNone(advance([1., 0.], [-1e-18, 0.], 1., 1., 2.)["onset"])
        # Exit partway along an exactly representable small radial step.
        h = 2.**-53
        half = advance([1.-h, 0.], [1.5*h, 0.], 1., 1., 1.)
        self.assertAlmostEqual(half["onset"], 2/3)
        self.assertAlmostEqual(half["slip_m"], .5*h, delta=1e-31)

    def test_scalar_work_and_vector_rule(self):
        for start, direction, end in (([1., 0.], [.5, -1.], 1.2), ([.4, .2], [0., 0.], .1),
                                      ([.3, .4], [.2, .2], 1.), ([1., 0.], [0., 1.], 1e-9),
                                      ([1., 0.], [-2., 1e-8], .25), ([1., 0.], [0., 1000.], .3)):
            args = start, direction, 1., end, 2.
            expected = advance(*args)["loss_J_m2"]
            self.assertAlmostEqual(loss(*args), expected, delta=max(1e-15, expected*1e-10))
        with self.assertRaises(ValueError):
            loss([0., 0.], [1., 0.], 1., 0., 1.)

    def test_release_limit(self):
        slip, work = _release(np.array([1., 0.]), np.array([0., 1.]), 1., 1.)
        r = advance([1., 0.], [0., 1.], 1., 1e-10, 1.)
        self.assertAlmostEqual(r["slip_m"], slip, delta=1e-8)
        self.assertAlmostEqual(r["loss_J_m2"], work, delta=1e-8)

    def test_direct_ode(self):
        # Start on the boundary with positive outward velocity.
        for slope in (.2, -.8):
            b = np.array([.5, -1.])

            def rhs(t, y):
                cap = 1+slope*t
                unit = y[:2]/cap
                rate = b @ unit-slope
                return [*(b-rate*unit), rate, cap*rate]

            ref = solve_ivp(rhs, (0., 1.), [1., 0., 0., 0.], rtol=1e-12, atol=1e-14)
            self.assertTrue(ref.success)
            r = advance([1., 0.], b, 1., 1+slope, 1.)
            np.testing.assert_allclose([*r["shear_Pa"], r["slip_m"], r["loss_J_m2"]],
                                       ref.y[:, -1], atol=1e-10, rtol=0.)

    def test_split_oblique_stroke(self):
        s, b = [.3, -.2], np.array([1.1, .71])
        full = advance(s, b, 1., .3, 1.)
        first = advance(s, .5*b, 1., .65, 1.)
        last = advance(first["shear_Pa"], .5*b, .65, .3, 1.)
        self.assertTrue(0 < full["onset"] < .5)
        self.assertLessEqual(math.hypot(*last["shear_Pa"]), .3)
        self.assertAlmostEqual(full["loss_J_m2"], first["loss_J_m2"]+last["loss_J_m2"])
        np.testing.assert_allclose(full["shear_Pa"], last["shear_Pa"], rtol=1e-13)
