import unittest

import numpy as np

from benchmarks.fin_contrasts import contrasts


class Contrasts(unittest.TestCase):
    def test_arbitrary_common_history(self):
        t = np.arange(4)
        x = np.arange(24.).reshape(4, 6)
        y = x+(t*t)[:, None]
        field = x.copy()
        field[:, 1] += 2
        out = contrasts(t, x, y, dict(model=field))
        drops = out["adjacent"]
        self.assertEqual(drops["shared_floor_K"], 0.)
        self.assertEqual(drops["models"]["model"]["second"]["channel_mean_K"], [-2, 2, 0, 0, 0])
        row = out["centered"]["models"]["model"]
        self.assertAlmostEqual(row["midpoint_from_pairs_K"], row["midpoint"]["rmse_K"])
        self.assertAlmostEqual(row["both_rmse_K"], row["midpoint"]["rmse_K"])
