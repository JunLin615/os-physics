import unittest

from scipy.integrate import quad
from benchmarks.patch_placement import study


class Placement(unittest.TestCase):
    def test_strip_moments(self):
        # Integrate strips normal to x. Mean y on a strip is affine in x,
        # so the best linear prediction from x alone also fits the plane.
        for row in study():
            if row["offset_mm"] > 0:
                self.assertEqual(row["status"], "incomplete")
                self.assertNotIn("mean_nm", row)
                self.assertAlmostEqual(row["uncovered_mm2"], .5**2/2)
                continue
            def integral(fn):
                return quad(lambda x: fn(x)*(9.5-x)*(x if row["ramp"] else 1),
                            0., 9.5, points=[-row["offset_mm"]])[0]
            area = integral(lambda x: 1)
            center = integral(lambda x: x)/area
            def z(x):
                return .6*max(0., x+row["offset_mm"])
            mean = integral(z)/area
            slope = integral(lambda x: (x-center)*z(x))/integral(lambda x: (x-center)**2)
            mse = integral(lambda x: (z(x)-mean-slope*(x-center))**2)/area
            self.assertAlmostEqual(row["mean_nm"], mean/2)
            self.assertAlmostEqual(row["mean_y_nrad"], -500*slope)
            self.assertAlmostEqual(row["final_residual_nm"], mse**.5)
