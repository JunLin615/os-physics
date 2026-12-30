import unittest

import numpy as np

from benchmarks.base_probe_wave_drag import POINT, SIZE, green
from benchmarks.base_probe_wave_quadrature import evaluate, system
from benchmarks.base_probe_wave_volume import study


class Quadrature(unittest.TestCase):
    def test_exact_tensor_energy_and_inertial_force(self):
        # Each component is a monomial in normalized coordinates.
        powers = np.array([[2, 1, 2], [1, 2, 1], [2, 2, 2]])
        coords = np.stack(np.meshgrid(*[np.linspace(0., 1., n) for n in (13, 3, 3)],
                                      indexing="ij"), axis=-1)[1:]
        field = np.array([(coords**p).prod(axis=-1) for p in powers]).ravel()
        k, m, load, sensor = system(2, 1, 1)

        def integral(p):
            return np.prod(np.array(SIZE)/(p+1))

        def derivative(i, j, a, b):
            p = powers[i]+powers[a]-np.eye(3)[j]-np.eye(3)[b]
            return integral(p)*powers[i, j]*powers[a, b]/SIZE[j]/SIZE[b]

        expected = 640*sum(derivative(i, i, j, j)+derivative(i, j, i, j)+derivative(i, j, j, i)
                           for i in range(3) for j in range(3))
        self.assertAlmostEqual((field @ k @ field)/expected, 1., places=12)
        self.assertAlmostEqual(field @ m @ field, sum(integral(2*p) for p in powers))
        np.testing.assert_allclose(-field @ load, [integral(p) for p in powers])
        np.testing.assert_allclose(sensor @ field, ((np.array(POINT)/SIZE)**powers).prod(axis=1))

    def test_same_load_and_diagonal_volume(self):
        for p in (1, 2):
            np.testing.assert_allclose(system(p, 0, 0)[2], system(p, 1, 1)[2], rtol=1e-13)
            independent = study(12//p, 2//p, p)
            np.testing.assert_allclose(evaluate(p, 0, 0)-green(48), independent["minus_green_m"],
                                       atol=1e-16, rtol=0.)
        self.assertGreater(np.linalg.norm(evaluate(2, 1, 1)-green(48), axis=1).max(), 1e-8)
        with self.assertRaises(ValueError):
            system(3, 0, 0)
