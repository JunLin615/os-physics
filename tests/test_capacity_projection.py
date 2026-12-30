import unittest

import numpy as np

from benchmarks.shoe_strip_roundtrip import compare
from os_physics import mesh


class CapacityProjection(unittest.TestCase):
    def test_coarse_space_and_moments(self):
        shape = [2, 1, 1]
        P = mesh.refinement(shape, 3)
        mass = np.linspace(.01, 1., P.shape[0])
        project, coarse = mesh.temperature_projection(shape, 3, mass)
        v = np.cos(np.arange(P.shape[1]))
        np.testing.assert_allclose(project(P @ v), v, atol=2e-15)
        t = np.sin(np.arange(len(mass)))
        u = project(t)
        np.testing.assert_allclose(P.T @ (mass*(t-P @ u)), 0., atol=2e-15)
        self.assertAlmostEqual(coarse @ u, mass @ t, delta=5e-15)
        for bad in (t[:-1], t[:, None], [np.nan]*len(t)):
            with self.assertRaises(ValueError):
                project(bad)

    def test_overshoot_retained(self):
        project, coarse = mesh.temperature_projection([1]*3, 2, np.ones(27))
        t = project(np.eye(27)[0])
        self.assertLess(min(t), 0.)
        self.assertAlmostEqual(coarse @ t, 1.)

    def test_strip(self):
        r = compare(bins=2, fixed=True, projection=True)
        self.assertLess(abs(r["coarse_defect_J"]), 1e-18)
        self.assertLess(abs(r["gate"]["exposure_change_K"]["mechanical"]), 1e-16)
