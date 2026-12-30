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
