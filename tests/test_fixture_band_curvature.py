import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_band import scan


class Curvature(unittest.TestCase):
    def test_analytic_peak_sensitivity(self):
        field = dict(tangent_free=csr_matrix([[100.]]), bulk_free=csr_matrix([[75.]]),
                     mass_free=csr_matrix([[1.]]))
        r = scan(field, [1.], [1., 2.], .5, .02)["largest_candidate"]
        exact = -2*1.5/(4*np.pi*np.sqrt(98.))
        self.assertAlmostEqual(r["stationary_shift_Hz_per_beta_scale"], exact, places=6)
        self.assertLess(r["squared_curvature_m2_N2_Hz2"], 0.)

    def test_nondiagonal_mixed_derivative(self):
        field = dict(tangent_free=csr_matrix([[10., -1.], [-1., 5.]]),
                     bulk_free=csr_matrix([[8., -1.], [-1., 4.]]),
                     mass_free=csr_matrix([[2., .25], [.25, 1.]]))

        def row(f, b):
            return scan(field, [1., .5], [f, f+.01], .2, b*.02)["samples"][0]

        h = 1.e-6
        key = "squared_slope_m2_N2_Hz"
        r = row(.3, 1.)
        mixed = (row(.3, 1+h)[key]-row(.3, 1-h)[key])/(2*h)
        curvature = (row(.3+h, 1.)[key]-row(.3-h, 1.)[key])/(2*h)
        self.assertAlmostEqual(mixed/r["mixed_m2_N2_Hz"], 1., places=6)
        self.assertAlmostEqual(curvature/r["squared_curvature_m2_N2_Hz2"], 1., places=6)
