from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_anisotropy import directional
from benchmarks.base_probe_continuum_residual import exposures, midpoint
from benchmarks.base_probe_exact_residual import work
from benchmarks.base_probe_fan import fan
from benchmarks.base_probe_ritz_integrals import analytic
from benchmarks.base_probe_staggered import INITIAL, TAU, WINDOWS, memory
from benchmarks.base_probe_staggered_bound import drive, study


class Continuum(unittest.TestCase):
    def test_traction_and_reinforcement(self):
        _, rays, c = fan(3, scale=1, component="y")
        self.assertEqual(sum(c), 0)
        self.assertEqual(sum(v[0]*a for v, a in zip(rays, c)), 1)
        self.assertEqual(sum(v[1]*a for v, a in zip(rays, c)), 0)
        # Unit zz strain throughout the volume. Isotropic inverse majorant.
        field = [{}, {}, {(0, 0, 1, 0): Q(1, 20)}]
        stress = [480000, 480000, 1440480]
        expected = Q(5*sum(x*x for x in stress)-sum(stress)**2, 5*960000*500)
        self.assertEqual(work([{}, {}, {}], field, Q(1), extra_z_Pa=480), expected)
        with self.assertRaises(ValueError):
            work([{}, {}, {}], field, Q(1), extra_z_Pa=-1)

    def test_trial_against_exponential(self):
        self.assertEqual(drive(Q(5, 1000)), (0, Q(-4, 5)))
        report = study()
        mass, stiffness, load, read = analytic(2)
        stiffness += 480*directional(2, 90.)
        acc = np.array([drive(Q(i, 1000)) for i in range(34)], float).T
        u, v = midpoint(np.asarray(mass, float), np.asarray(stiffness, float),
                        np.asarray(load[:, 1:], float), acc, 20., .0001, .001)
        trial = memory(WINDOWS, INITIAL, TAU)
        for j, axis in enumerate((read.reshape(3, -1)[[0, 2, 1]].ravel(), read)):
            trial[:, j] += exposures(.001, TAU, WINDOWS, axis @ u[:, :-1], axis @ v[:, :-1],
                                     axis @ np.diff(v)/.001)
        for row, value in zip(report["rows"], trial, strict=True):
            np.testing.assert_allclose(row["approximate_trial_m"], value, rtol=0., atol=1e-14)
            for lo, hi in zip(row["lower_m"], row["upper_m"]):
                self.assertLess(Q(lo), 0)
                self.assertGreater(Q(hi), 0)
