"""Recheck signed analytic Ritz apertures by separate area and point histories."""
from functools import partial
import unittest

import numpy as np

from benchmarks.base_probe_aperture_path import mean, ritz
from benchmarks.base_probe_brick_gates import square
from benchmarks.base_probe_signed_path import trace
from benchmarks.base_probe_signed_space import spectra


class AperturePath(unittest.TestCase):
    def test_weights(self):
        for p in (2, 3, 4):
            for vertex in ((77, 58), (77, 54), (98, 2)):
                axis = [0., .8, .6]
                np.testing.assert_allclose(mean(p, axis, vertex, 4),
                                           square(p, vertex, axis, width_mm=4),
                                           rtol=0, atol=1e-15)
        with self.assertRaises(ValueError):
            mean(2, axis, (99, 2), 4)

    def test_trajectory(self):
        samples = [0., .004, .0137, .029, .04]
        first, second = [trace(2, samples, assembly=partial(
            spectra, read=partial(square, width_mm=w)))[0] for w in (4, 0)]
        signal, report = trace(2, samples, assembly=ritz)
        self.assertGreater(max(abs(signal)), 1e-12)
        self.assertLess(max(map(abs, report["expm_minus_residues_pm"])), 1e-7)
        np.testing.assert_allclose(signal, first-second, rtol=0, atol=1e-17)
