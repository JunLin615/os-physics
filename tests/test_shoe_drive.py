import unittest

import numpy as np

from benchmarks.shoe_recouple import compare
from benchmarks.shoe_stroke_history import history


class Drive(unittest.TestCase):
    def test_series_reversal(self):
        # Two unit springs reach the unit force limit at command 2.
        # Travel to 3 dissipates 1, return to zero stays elastic.
        row = history([[1.]]*3, [1.], [0., 3., 0.], [0., 1., 2.],
                      mu=1., kt_Pa_m=1., drive_N_m=1.)
        a, b = row["steps"]
        self.assertAlmostEqual(a["spring_J"], .5)
        self.assertAlmostEqual(a["position_m"], 2.)
        self.assertAlmostEqual(b["position_m"], .5)
        self.assertAlmostEqual(b["reaction_N"], .5)
        self.assertAlmostEqual(row["dissipated_J"], 1.)

    def test_two_caps_and_release(self):
        # At contact position 2 the patches resist 1 + 2*2 N.
        p = [[1., 4.]]*2+[[-1., -1.]]
        row = history(p, [1., 2.], [0., 7., 7.], [0., 1., 2.],
                      mu=1., kt_Pa_m=1., drive_N_m=1.)
        a, b = row["steps"]
        self.assertAlmostEqual(a["position_m"], 2.)
        self.assertAlmostEqual(a["dissipated_J"], 1.)
        self.assertAlmostEqual(b["position_m"], 7.)
        self.assertEqual(b["spring_J"], 0.)
        self.assertLess(row["max_abs_residual_J"], 1e-12)

    def test_heating(self):
        run, = compare(1, n=1, level=2, seeds=[0.], drive_N_m=1e7)["runs"]
        self.assertEqual(run["status"], "within_source_tolerance")
        row = run["iterations"][-1]
        self.assertGreater(row["deposited_J"], 0.)
        for step in row["loss"]["steps"]:
            self.assertAlmostEqual(1e7*(step["command_m"]-step["position_m"]),
                                   -step["reaction_N"], delta=1e-12)
        for k in (np.inf, np.nan, 0., -1.):
            with self.assertRaises(ValueError):
                compare(drive_N_m=k)
