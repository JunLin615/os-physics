import unittest

import numpy as np

from benchmarks.base_probe_arrival_plane import (END, GATES, SIDE, acceleration, base, line,
                                                  loads, normal, readout, study)


class Plane(unittest.TestCase):
    def test_linear_displacement_generates_boundary_traction(self):
        x, my, operator, bound = acceleration(2, 3)
        _, mx, _, _ = line(.2, 4, 3)
        strain = np.repeat(x, len(my))
        mass = np.outer(mx[1:], my)
        for component in (0, 1):
            u = np.zeros((2, len(strain)))
            u[component] = strain
            result = (operator @ u.ravel()).reshape(2, len(x), -1)*mass
            expected = np.zeros_like(result)
            expected[component, -1] = -640*(3 if component == 0 else 1)*my
            expected[1-component, :, 0] = 640*mx[1:]
            expected[1-component, :, -1] = -640*mx[1:]
            np.testing.assert_allclose(result, expected, atol=1e-10, rtol=0)
        self.assertLess(np.max(np.abs(np.linalg.eigvals(operator.toarray()))), bound)

    def test_mixed_boundary_and_delay(self):
        y, *_ = line(.1, 3, 4)
        self.assertAlmostEqual(readout(3, 4) @ y**4, .073**4)
        times = np.array([0., .0001])
        np.testing.assert_allclose(base(times)[1], np.array([3250., -2000.])*1e-12/6)
        values = loads(np.array([0., .2]), times, .01)
        np.testing.assert_array_equal(values[:, :, 1], 0.)
        expected = 640/.01*.5e-8*np.array([-2000/np.sqrt(640), 3250/np.sqrt(1920)])
        np.testing.assert_allclose(values[:, 1, 0], expected)
        self.assertLess(GATES[0, 1]*1e-6, SIDE)
        self.assertGreater(GATES[1, 0]*1e-6, SIDE)
        self.assertLess(GATES[-1, 1]*1e-6, END)
        self.assertAlmostEqual(normal()[0]*1e12, .558652548)

    def test_both_paths_and_stability_guard(self):
        for direct in (True, False):
            report = study(3, 2, direct=direct)
            self.assertTrue(np.isfinite(report["side_mean_m"]).all())
        with self.assertRaises(ValueError):
            study(1, 2, 4)
        with self.assertRaises(ValueError):
            study(8, 10, 10)
