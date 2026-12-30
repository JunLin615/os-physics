import unittest

import numpy as np

from benchmarks.feedback_solid_grade import grade, compare


class GradedPrism(unittest.TestCase):
    def test_spacing(self):
        g = grade(6, 4, 2., 2.)
        self.assertEqual(g["x"], g["y"])
        np.testing.assert_allclose(np.array(g["x"])+g["x"][::-1], 1.)
        self.assertAlmostEqual(g["x"][4]-g["x"][3], 1/18)
        self.assertEqual(g["z"][1], 1/16)
        with self.assertRaisesRegex(ValueError, "positive"):
            grade(6, 4, 0., 2.)

    def test_independent_shifts(self):
        rows = list(compare(6, 4, 3, rises=[10.]))
        for row in rows:
            self.assertEqual(row["cells"], 432)
            self.assertAlmostEqual(row["intercepted_fraction"], .5)
            self.assertLess(row["singular"][-1], 1e-6)
        first, deep, front, both = rows
        self.assertGreater(front["incident_W"], first["incident_W"])
        self.assertLess(both["incident_W"], deep["incident_W"])
