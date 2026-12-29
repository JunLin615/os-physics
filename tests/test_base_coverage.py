from importlib.util import find_spec
import unittest

import numpy as np

from benchmarks.base_hex import _axis_mean, assemble, footprint, study


class Sensor(unittest.TestCase):
    def test_moments(self):
        nodes = np.linspace(0., .1, 4)
        points = np.linspace(0., .1, 7)
        for a, b in ((.023, .094), (.031, .034), (.09, .1)):
            weights = _axis_mean(nodes, a, b)
            self.assertAlmostEqual(sum(weights), 1.)
            self.assertAlmostEqual(weights @ points, (a+b)/2)
            self.assertAlmostEqual(weights @ points**2, (a*a+a*b+b*b)/3)

    def test_clipping(self):
        box = [-.01, .01, .085, .105]
        with self.assertRaises(ValueError):
            footprint(box)
        with self.assertRaises(ValueError):
            footprint(box, "false")
        row = footprint(box, True)
        self.assertAlmostEqual(row["coverage"], .375)
        self.assertEqual(row["active_m"], [0., .01, .085, .1])
        for bounds in [(.11, .12, 0., .1), (.05, .04, 0., .1),
                       (0., .1, 0., np.nan), (.01, .02)]:
            with self.assertRaises(ValueError):
                footprint(bounds, True)

    @unittest.skipUnless(find_spec("skfem"), "optional scikit-fem")
    def test_face_assembly(self):
        # Check the complete vector against scikit-fem facet quadrature.
        full = assemble(2)[3]
        sub = [assemble(2, bounds_m=[a, b, 0., .1])[3]
               for a, b in [(0., .031), (.031, .1)]]
        np.testing.assert_allclose(.31*sub[0]+.69*sub[1], full, atol=1e-14, rtol=0.)

    @unittest.skipUnless(find_spec("skfem"), "optional scikit-fem")
    def test_partial_clock(self):
        row = study(1, bounds_m=[.09, .11, .04, .06], allow_partial=True)
        self.assertAlmostEqual(row["sensor"]["coverage"], .5)
        self.assertAlmostEqual(row["sensor"]["active_m2"], .0002)
        self.assertAlmostEqual(row["end_area_m2"], .01)
        self.assertLess(abs(row["maximum"]["modal_rad"]-row["maximum"]["witness_rad"]),
                        1e-14)
