import unittest

import numpy as np

from benchmarks.base_probe_wave import echoes, request, series, solve


class AxialEcho(unittest.TestCase):
    def test_reflections_against_continuous_modes(self):
        expected = echoes()
        for count in (8, 64, 8192):
            values, radius = series(count)
            self.assertLess(np.max(abs(values-expected)), radius)
        self.assertLess(radius, 1e-13)
        with self.assertRaises(ValueError):
            series(0)

    def test_before_wave_arrives(self):
        # Up to 4 ms the absolute tip stays fixed. Integrate the lagged
        # negative base motion directly by an independent ODE.
        from scipy.integrate import solve_ivp

        def rhs(t, x):
            return [x[1], np.interp(t, [0, .001, .004], [0, .6, -.8]),
                    (-x[0]-x[2])/.0017, x[2]]

        x = [0., 0., -23e-9, 0.]
        for span in ((0., .001), (.001, .004)):
            result = solve_ivp(rhs, span, x, rtol=1e-10, atol=1e-20)
            self.assertTrue(result.success)
            x = result.y[:, -1]
        self.assertAlmostEqual(x[3]/.004, echoes()[0], delta=1e-16)

    def test_coarse_failure_kept(self):
        self.assertEqual(request(12, True)["count"], 48)
        delta = solve(6, False)-echoes()
        np.testing.assert_allclose(delta*1e9, [-.028, -26.308, 70.190, 9.339], atol=.001)
