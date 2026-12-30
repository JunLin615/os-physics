import unittest

import numpy as np

from benchmarks.shoe_strip_balance import stroke
from benchmarks.shoe_strip_restart import compare
from os_physics import mesh


class Restart(unittest.TestCase):
    def test_nested(self):
        def grid(n):
            g = mesh.solve([2*n, n, 3*n], [.02, .01, .01], "bench")
            ids = np.array(g["tetrahedra"])
            weights = np.bincount(ids.ravel())/ids.size
            return np.array(g["nodes_m"]), weights

        x, a = grid(1)
        for n in (1, 2, 3):
            y, b = grid(n)
            P = mesh.refinement([2, 1, 3], n)
            np.testing.assert_allclose(P @ x, y, atol=1e-17)
            np.testing.assert_allclose(P.T @ b, a, atol=1e-16)
            np.testing.assert_allclose(P @ np.ones(len(x)), 1.)
            self.assertGreater(P.data.min(), 0.)
        with self.assertRaises(ValueError):
            mesh.refinement([1, 1, 1], 0)

    def test_coupled(self):
        r = compare(1, 1)
        self.assertFalse(r["pair_exceeded"])
        self.assertLess(abs(r["history_defect_J"]), 1e-14)
        self.assertGreater(r["bath_J"], 0.)

    def test_unmatched(self):
        options = dict(fixed=True, durations_s=[.001], entry=True, ramp=True, level=0)
        old = stroke([0.], **options)
        refined, = stroke([0.], divisions=2, restart=old, **options)
        self.assertLess(abs(refined["remap_defect_J"]), 1e-19)
        self.assertAlmostEqual(refined["energy_J"]-refined["storage_J"],
                               old[0]["energy_J"], delta=1e-19)
        for shape in ([1, 1, 2], [1, 2, 1]):
            with self.assertRaisesRegex(ValueError, "nested"):
                stroke([0.], shape=shape, restart=old, **options)
