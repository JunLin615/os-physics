import unittest

import numpy as np

from benchmarks.contact_fronts import assess, exact, study


class ContactFrontTest(unittest.TestCase):
    def test_hidden_band(self):
        with self.assertRaisesRegex(ArithmeticError, "unresolved"):
            assess([0., .01])

    def test_front_and_work(self):
        coarse = list(study())[-1]
        refined = list(study(interior=True))[-1]
        for row in (coarse, refined):
            local = row["local"]
            for (a, b), x in zip(local["brackets_m"], exact()["front_m"]):
                self.assertLess(a, x)
                self.assertLess(x, b)
                self.assertAlmostEqual(b-a, .0025/32)
            self.assertLess(abs(local["normal_error_N"]), .0003)
            self.assertLess(abs(local["shear_error_N"]), .00001)
            self.assertEqual(local["cells"], row["uniform"]["cells"])
        np.testing.assert_allclose(coarse["local"]["brackets_m"], refined["local"]["brackets_m"])
        self.assertLess(coarse["local"]["slip_work_error_J"], -2.e-8)
        self.assertLess(abs(refined["local"]["slip_work_error_J"]), 6.e-11)
