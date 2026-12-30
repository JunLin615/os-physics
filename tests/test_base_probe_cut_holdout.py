import unittest

import numpy as np

from benchmarks.base_probe_cut import held_range, study


class DoubletHoldout(unittest.TestCase):
    def test_two_arcs_and_stationary_points(self):
        train = np.array([[0., 1., 0.]])
        held = np.array([[0., 1., 0.], [0., 0., 1.]])
        row = held_range(train, held, .5)
        np.testing.assert_allclose(row["ranges_m"], [[-.5, .5], [-1., 1.]])
        self.assertIsNone(held_range(held, held, .5)["ranges_m"])

    def test_holdout_does_not_fit(self):
        fit = study(2, 8)["joint_windows"]
        row = study(2, 8, .07, .001)["joint_windows"]
        hold = row.pop("holdout")
        np.testing.assert_allclose(fit["coefficients_m"], row["coefficients_m"])
        c, x, y = np.array(hold["coefficients_m"]).T
        radius = np.hypot(x, y)
        np.testing.assert_allclose(hold["ranges_m"], np.column_stack((c-radius, c+radius)))
        with self.assertRaises(ValueError):
            study(2, 8, .01)
