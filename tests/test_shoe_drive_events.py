import unittest

import numpy as np

from benchmarks.shoe_drive_events import compare, ramp


class Events(unittest.TestCase):
    def test_reversal(self):
        # Unload from +1 to -1 over 4 command units, then slide by 1.
        row = ramp([1.], [1.], -5., 10., 1., mu=1., kt_Pa_m=1., initial_Pa=[1.])
        self.assertEqual(row["onset_s"], [8.])
        self.assertAlmostEqual(row["drive_work_J"], 1.)
        self.assertAlmostEqual(row["dissipated_J"], 1.)
        self.assertAlmostEqual(row["travel_m"], -3.)

    def test_ties(self):
        # Two already at yield. The last one remains elastic.
        row = ramp([2., 1., 1.], [1.]*3, 1., 3., 1., mu=1., kt_Pa_m=1.,
                   initial_Pa=[0., 1., 1.])
        self.assertEqual(row["onset_s"], [None, 0., 0.])
        self.assertEqual(row["sliding_m2_s"], 6.)
        self.assertEqual(row["dissipated_J"], 1.)
        self.assertAlmostEqual(row["residual_J"], 0.)
        with self.assertRaises(ValueError):
            ramp([0.], [1.], 1., 1., 1.)

    def test_hold(self):
        result = compare()
        ref = result["analytic"]
        np.testing.assert_allclose(ref["onset_s"], np.array([.6, 1.56])*.00125/1.75)
        self.assertLess(abs(ref["residual_J"]), 1e-18)
        for row in result["trials"]:
            self.assertLess(abs(row["loss_error_J"]), 1e-18)
        self.assertGreater(result["trials"][0]["sliding_error_m2_s"], .4*ref["sliding_m2_s"])
        self.assertLess(abs(result["trials"][-1]["sliding_error_m2_s"]), .02*ref["sliding_m2_s"])
