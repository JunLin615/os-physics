import unittest

import numpy as np

from benchmarks.fixture_sensors import response


class Subspace(unittest.TestCase):
    def test_repeated_modes(self):
        k = np.array([[3., 1.], [1., 2.]])
        rows = np.array([[1., 2.], [1., -1.]])
        r = np.array([[.6, .8], [-.8, .6]])
        a = response([2., 2.], k, rows, [0., .3], .1, .04)
        b = response([2., 2.], r.T @ k @ r, rows @ r, [0., .3], .1, .04)
        for key in a:
            np.testing.assert_allclose(a[key], b[key], atol=1.e-13)
        np.testing.assert_allclose(a["real_m_N"][0], [1.25, -.25])

    def test_derivatives(self):
        def run(a, b):
            return response([2., 4.], [[2., .4], [.4, 3.]], [[1., 1.]], [.2, .5], a, b)
        center = run(.1, .2)
        h = 1.e-5
        for i in range(2):
            def perturb(e):
                return run(.1*(1+e*(i == 0)), .2*(1+e*(i == 1)))
            for key in ("real_m_N", "imag_m_N"):
                fd = (np.array(perturb(h)[key])-perturb(-h)[key])/(2*h)
                np.testing.assert_allclose(fd, np.array(center["sensitivity_"+key])[:, :, i],
                                           atol=1.e-10)
        self.assertGreater(min(center["sensitivity_singular_m_N"]), 0.)

    def test_blind(self):
        out = response([1.], [[1.]], [[1.]], [0.], 1., 1.)
        self.assertEqual(out["sensitivity_singular_m_N"], [0., 0.])
        out = response([1.], [[1.]], [[1.]], [1/(2*np.pi)], 0., 0.)
        self.assertIn("unresolved", out)
