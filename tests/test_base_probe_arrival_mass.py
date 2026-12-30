import unittest

import numpy as np

from benchmarks.base_probe_arrival_mass import study


class ArrivalMass(unittest.TestCase):
    def test_matching_history_and_changed_cross_response(self):
        full, blend, diagonal = study(6, check=True)["rows"]
        self.assertLess(np.max(np.abs(full["series_minus_history_m"])), 1e-15)
        self.assertGreater(full["norms_m"][-1], blend["norms_m"][-1])
        self.assertGreater(blend["norms_m"][-1], diagonal["norms_m"][-1])
        self.assertGreater(diagonal["norms_m"][-1], 1e-8)
        self.assertGreater(full["y_from_x_m"][-1], 2e-8)
        self.assertLess(full["x_from_y_m"][-1], -1e-8)
        for row in (full, blend):
            x = row["cubic_per_jerk"][0][0]
            self.assertGreater(abs(x), 1e-10)
            np.testing.assert_allclose(row["cubic_per_jerk"], x*np.eye(2), atol=1e-16, rtol=0)
        np.testing.assert_array_equal(diagonal["cubic_per_jerk"], np.zeros((2, 2)))
