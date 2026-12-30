from itertools import product
import unittest

import numpy as np

from benchmarks.panel_lag_cover import study
from benchmarks.panel_lag_grid import compare
from benchmarks.probe_depth_witness import value


class LagCoverGrid(unittest.TestCase):
    def test_common_lag_difference(self):
        box = [[.99999, 1.00001], [.9998, 1.0002]]
        cover = dict(leaves=[dict(state="unresolved", lag_scales=box), dict(state="excluded")])
        result = study(cover, [32], [7], denominator=16, outer=.3, axial=512, transverse=64)
        row, = result["grids"]
        self.assertEqual(row["rows"][0]["state"], "unresolved")
        self.assertGreater(row["shared_K"][0], row["independent_K"][0])
        self.assertLess(row["shared_K"][1], row["independent_K"][1])
        for fast, slow in product(np.linspace(*box[0], 3), np.linspace(*box[1], 3)):
            a = value(1/16, .3, fast*.0025, 512, 64)[0]
            b = value(1/16, .3, slow*.0045, 512, 64)[0]
            point = dict(fast_s=fast*.0025, slow_s=slow*.0045, slow_scale=slow,
                         sign=0, rise_K=.75*a+.25*b, radius_K=0.)
            witness = dict(depth_m=.01/16, outer_weight=.3, trials=[point], limit_K=.4)
            trial, = compare(witness, 32, 7, 16)["trials"]
            for k, v in (("shared_K", trial["difference_K"]), ("grid_K", trial["rise_K"]),
                         ("smooth_K", point["rise_K"])):
                self.assertLessEqual(row[k][0], v)
                self.assertGreaterEqual(row[k][1], v)

    def test_no_retained_boxes(self):
        result = study(dict(leaves=[dict(state="excluded")]), [8], [4], 8, axial=16, transverse=4)
        self.assertIn("unresolved", result["grids"][0])
