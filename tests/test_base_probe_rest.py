import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.base_probe_rest import L, compare, factor, product
from benchmarks.base_probe_rest_time import propagate
from benchmarks.base_probe_ritz_time import reference
from benchmarks.base_probe_staggered import CROSS, TAU


class PulseEnclosure(unittest.TestCase):
    def test_two_damping_regimes(self):
        gates = CROSS.windows[-1]-np.array([0., 398.3])[:, None]/1000*1e-6
        for lam in (4827., 865251189.):
            g = CROSS.drive[:, :1]
            obs = propagate([lam], np.ones((1, 1)), g, np.ones((1, 1)), gates)
            expected = reference([lam], [1.], g, CROSS.times, TAU, gates.ravel(), 70)
            for [(a, b)], x in zip(obs, expected, strict=True):
                self.assertLess(a, x)
                self.assertGreater(b, x)

    def test_box_decision(self):
        x = dict(each_axis_m=1e-10, trial_m=[[[v, v], [0., 0.]] for v in (0., 1e-8, -2e-8)])
        y = dict(each_axis_m=1e-10, trial_m=[[[0., 0.], [0., 0.]]]*3)
        self.assertEqual([r["status"] for r in compare(x, y)], ["within", "unresolved", "above"])

    @unittest.skipUnless(np.finfo(L).nmant >= 63, "extended precision needed")
    def test_factor_envelope(self):
        mass = np.array([[2., 1.], [1., 3.]])
        m = csr_matrix(mass, dtype=L)
        rhs = np.array([[1., 2.], [-1., 0.]], dtype=L)
        r, err = product(m, rhs)
        np.testing.assert_array_equal(r, [[1., 4.], [-2., 2.]])
        err += .1
        radius = factor(mass, 1)(r, err)
        for a in (-1, 1):
            for b in (-1, 1):
                z = np.asarray(r+err*np.array([[a], [b]]), float)
                self.assertTrue(np.all(radius**2 >= (z*np.linalg.solve(mass, z)).sum(axis=0)))
        with self.assertRaises(ValueError):
            factor(mass*1e-8, 1)
