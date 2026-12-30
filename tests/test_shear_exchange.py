import unittest

import numpy as np

from benchmarks.shear_memory import compare as reference
from benchmarks.shear_exchange import compare
from os_physics.shear_memory import pair_history


class Exchange(unittest.TestCase):
    def test_limits(self):
        for delay in (0., .006):
            row = compare(delay)
            old = reference(delay == 0.)
            for key in ("friction", "bulk"):
                self.assertAlmostEqual(row[f"return_{key}_J_m2"], old[f"mean_{key}_J_m2"])
        for delay in (.0001, .001, .005):
            self.assertLess(abs(compare(delay)["mean_residual_J_m2"]), 1e-14)

    def test_material_order(self):
        start = np.array([[1., 2., 3.], [4., 5., 6.]])
        k = start+1.
        stages = [dict(duration_s=.5, partner=p, travel_m=[1.]*3, cap_Pa=[None]*3)
                  for p in ([1, 2, 0], [0, 2, 1])]
        r = pair_history(start, k, 1., stages)
        np.testing.assert_allclose(r["extension_m"], start*np.exp(-1))
        viscous = sum(np.array(t["viscous_J_m2"]) for t in r["intervals"])
        np.testing.assert_allclose(viscous, .5*k*start**2*(1-np.exp(-2)))
        self.assertLess(abs(r["mean_residual_J_m2"]), 1e-13)
        for bad in ([0, 0, 1], [0, 1], [0, 1, 3]):
            with self.assertRaises(ValueError):
                pair_history(start, k, 1., [dict(stages[0], partner=bad)])

    def test_mixed_pair(self):
        k = [[2., 1.], [3., 4.]]
        r = pair_history([[0., 0.], [0., 0.]], k, 1.,
                         [dict(duration_s=1., partner=[1, 0], travel_m=[3., 1.],
                               cap_Pa=[100., None])])
        np.testing.assert_allclose(r["extension_m"], [[2., 0.], [0., 1.]])
        self.assertLess(abs(r["mean_residual_J_m2"]), 1e-14)
