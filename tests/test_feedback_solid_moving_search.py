import unittest

import numpy as np

from benchmarks.feedback_solid_modes import model
from benchmarks.feedback_solid_moving_search import search


class MovingSearch(unittest.TestCase):
    def test_low_and_warm_candidates(self):
        result = search(4, 2, 3, 3.4777366, [7., 13., 13., 13.8, 60.])
        self.assertIn("unresolved", result["trials"][-1])
        self.assertEqual(result["trials"][1]["candidate"], result["trials"][2]["candidate"])
        candidates = sorted(result["candidates"], key=lambda row: row["peak_K"])
        self.assertEqual(len(candidates), 3)
        np.testing.assert_allclose([row["peak_K"] for row in candidates],
                                   [307.27868, 313.63441, 313.64844], atol=1e-4, rtol=0.)
        for row in candidates:
            d, H, _, heat, _, error = model(dict(row, n=4, depth=2, order=3, incident_W=3.4777366))
            self.assertLess(error, 1e-14)
            self.assertLess(abs(H @ d-heat(d)).max(), 1e-10)
            self.assertAlmostEqual(row["intercepted_W"]+row["missed_W"], 3.4777366)

    def test_power_and_distance(self):
        for watts, separation in [(0., 1.), (1., -1.)]:
            with self.assertRaises(ValueError):
                search(4, 2, 3, watts, [1.], separation)
