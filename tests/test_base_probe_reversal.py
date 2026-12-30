import unittest

import numpy as np
from scipy.linalg import eigh

from benchmarks.base_probe_reversal import DRIVE, TIMES, WINDOWS, control, errors, ritz
from benchmarks.base_probe_ritz import assemble, product, trace
from benchmarks.base_sync import _propagate


class Reversal(unittest.TestCase):
    def test_bipolar_quadrature_and_time_propagation(self):
        # Independent assembly and state propagation at a smaller degree.
        p = 2
        mass, k, load = assemble(p)
        from benchmarks.base_probe_anisotropy import directional
        k += np.asarray(480*directional(p, 90.), float)
        w, modes = eigh(k, mass)
        y, z = [trace(p, a, b, a, b, 0.)[0] for a, b in ((.07, .09), (.05, .07))]
        force = np.outer(-DRIVE, load[:, 1] @ modes)
        reduced, full = ritz(p, 9)
        for j, axis in enumerate(np.eye(3)[1:]):
            read = np.kron(axis, product(np.full(2*p, 2.), y, z)) @ modes
            for n, expected in ((9, reduced), (len(w), full)):
                area = _propagate(w[:n], read[:n], force[:, :n], TIMES, WINDOWS.ravel(),
                                  20+.0001*w[:n], .005, False, integrate=True)
                means = (np.diff(area.reshape(2, 2))/np.diff(WINDOWS))[:, 0]
                np.testing.assert_allclose(means, expected[:, j], atol=1e-16, rtol=0.)

    def test_vector_limit_and_point_bound(self):
        self.assertFalse(errors(np.array([[8., 8.]])*1e-9, np.zeros((1, 2)))["within"])
        self.assertAlmostEqual(np.diff(TIMES) @ (DRIVE[1:]+DRIVE[:-1]), 0., delta=1e-17)
        check = control()
        self.assertTrue(check["bounds_cover"])
        self.assertEqual(check["count"], 172)
