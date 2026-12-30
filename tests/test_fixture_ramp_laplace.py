from math import cos
import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_ramp_laplace import check, invert, primitive, ramp


class RampLaplace(unittest.TestCase):
    def test_unit_oscillator(self):
        # u'' + u = t/2, u = (t - sin t)/2.
        unit = csr_matrix([[1.]])
        args = unit, unit, 0*unit, np.ones(1), np.ones(1), 2.
        transform = primitive(*args)
        for t in (.5, 1.5):
            self.assertAlmostEqual(invert(transform, t), (t*t/2+cos(t)-1)/2, delta=1.e-9)
        self.assertAlmostEqual(ramp(*args, 512, (.5, 1.5)), (1+cos(1.5)-cos(.5))/2, delta=1.e-6)

    def test_unit_mass_one_step(self):
        unit = csr_matrix([[1.]])
        # u'' = t, h=1. v(1)=1/2, interpolated u=t²/4.
        result = ramp(unit, 0*unit, 0*unit, np.ones(1), np.ones(1), 1., 1, (0., 1.))
        self.assertAlmostEqual(result, 1/12)

    def test_bad_resolution_and_failure(self):
        for kwargs in (dict(steps=[]), dict(orders=[0]), dict(shift=np.nan)):
            with self.assertRaises(ValueError):
                check(**kwargs)
        with patch("benchmarks.fixture_ramp_laplace.prepare", return_value=dict(unresolved="heat")):
            self.assertEqual(check()["unresolved"], "heat")

    def test_images_against_oscillator(self):
        from benchmarks.fixture_ramp_laplace import alias_scale, extrapolate, odd_tail

        # u(t)=t-sin(t). Integrated response A=t²/2+cos(t)-1.
        gate = (.5, 1.5)
        unit = csr_matrix([[1.]])
        scale = alias_scale(unit, np.ones(1), np.ones(1), 1., gate)
        self.assertAlmostEqual(scale, 2.5)

        def image(j):
            a, b = [(2*j+1)*t for t in gate]
            return (b*b-a*a)/2+cos(b)-cos(a)

        def periodic(shift):
            return sum(image(j)*np.exp(-2*j*shift) for j in range(100))

        for n in (1, 2):
            self.assertAlmostEqual(odd_tail(1., n),
                                   sum((2*j+1)**2*np.exp(-2*j) for j in range(n, 100)))
        low, high = periodic(1.), periodic(2.)
        result = extrapolate(scale, 1., 2., low, high)
        self.assertLess(abs(high-image(0)), result["high_alias_nrad_K"])
        self.assertLess(abs(result["mean_nrad_K"]-image(0)), result["remaining_alias_nrad_K"])
        self.assertLess(result["remaining_alias_nrad_K"], result["high_alias_nrad_K"])

    def test_single_image_cancels(self):
        from benchmarks.fixture_ramp_laplace import extrapolate

        y = [3.+7.*np.exp(-2*s) for s in (2., 3.)]
        self.assertAlmostEqual(extrapolate(1., 2., 3., *y)["mean_nrad_K"], 3.)
        with self.assertRaises(ValueError):
            check(shift=10., lower_shift=10.)
        with self.assertRaises(ArithmeticError):
            extrapolate(1., 10., 200., *y)
