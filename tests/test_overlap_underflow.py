import unittest
import numpy as np

from os_physics import mesh, thermal_overlap
from os_physics._rational_overlay import region


class TinyTemperature(unittest.TestCase):
    def test_positive_volume(self):
        a = mesh.solve([1]*3, [1.]*3, "probe")
        b = mesh.solve([2, 1, 1], [1.]*3, "probe")
        for exact in (False, True):
            options = dict(rational_clip=True, exact_moments=exact)
            with self.assertRaisesRegex(ArithmeticError, "variance"):
                thermal_overlap.solve(a, b, [1e-200]+[0.]*7, 1., **options)
            row = thermal_overlap.solve(a, b, [1e-200]*8, 1., **options)
            self.assertEqual(row["cell_variance_K2"], [0.]*12)

    def test_cancelled_mean(self):
        tiny = float.fromhex("0x1p-1074")
        xyz = np.array([[0., 0., 0.], *np.eye(3)])
        with self.assertRaisesRegex(ArithmeticError, "region mean"):
            region(np.eye(4), xyz, [0], [xyz], [range(4)], [1., -1., tiny, 0.])
        grid = mesh.solve([1]*3, [1.]*3, "probe")
        values = np.zeros(8)
        values[grid["tetrahedra"][0]] = [1., -1., tiny, 0.]
        # Keep all cell variances representable by assigning +1 at the
        # common first vertex of the six tetrahedra.
        with self.assertRaisesRegex(ArithmeticError, "cell mean"):
            thermal_overlap.solve(grid, grid, values, 1., rational_clip=True, exact_moments=True)
