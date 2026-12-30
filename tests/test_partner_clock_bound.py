import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.shoe_partner_clock_bound import decompose, study


class ClockBound(unittest.TestCase):
    def test_two_bin_power_contact_interaction(self):
        def gain(*a):
            return np.array(a, dtype=float).reshape(1, 1, -1, 1)

        d = decompose(gain(3, 9, 9, 5), gain(1, 3, 2, 2), gain(2, 1), 2)
        # Uniform energy [2,2] then [4,4]. Keep actual deposits [1,3] then [7,1].
        q = gain(1, 3, 7, 1)
        actual = {k: float((g*q).sum()) for k, g in d.items()}
        self.assertEqual(actual, dict(total=82., power=2., contact=56.,
                                      interaction=16., consistency=8.))

    def test_deposit_and_forward_crosscheck(self):
        path = Path(__file__).resolve().parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(path.read_text())["corrected"]
        for r in rows:
            r["cell_means_K"] = [0.]*12
            r["platen"]["nu"] = .25
        settings = dict(depth=(1, 1), plane=1, plate_plane=1, bins=2, allocation=1, strip_order=1)
        for group in [True, 1, 2.0]:
            with self.assertRaises(ValueError):
                study(rows, group=group, **settings)
        r = study(rows, **settings)
        self.assertLess(r["forward_gap_N"], 1e-14)
        self.assertLess(r["closure_N"], 1e-17)
        self.assertLess(r["source_gap_J"], 1e-17)
        self.assertLess(r["parts"]["consistency"]["maximum_N"][1], 1e-14)
        self.assertGreater(r["parts"]["total"]["maximum_N"][0], 0.)
        for v in r["parts"].values():
            self.assertEqual(v["saves_N"][0], [0., 0.])
            self.assertEqual(np.shape(v["centre_N"]), (len(rows), 24))
