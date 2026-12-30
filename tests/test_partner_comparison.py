import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.shoe_partner_comparison import audit, compare
from benchmarks.shoe_partner_rebalance import segment_snapshots


class PairComparison(unittest.TestCase):
    def test_insulated_impulse_and_empty_leg(self):
        # Unit heat capacity at each node. One shoe pulse at (+y,0),
        # one platen pulse at (0,0). No diffusion or interbody exchange.
        bank = dict(C=np.eye(13), K=np.zeros((13, 13)), ids=np.arange(13), ns=9,
                    dt=.5, contact=np.zeros((4, 13, 13)))
        piece = dict(shoe_J=2., shoe_yz_m=[.01,0.], fraction=[.5,1.], bin=1,
                     nodes=[0,1,3], mean=dict(direction_bound=dict(time=[.5,.5],
                                                                  centre=[1.,0.,0.])))
        report = {}
        segment_snapshots(bank, [(0, 4., piece)], dict(plane=2, plate_plane=1, allocation=2),
                          3, 2, report)
        first, second = report["pulse_history"]
        self.assertEqual(first, dict(shoe_source_J=2., platen_source_J=4., storage_J=6.,
                                     shoe_mean_K=.5, shoe_change_y_K=1.,
                                     platen_mean_K=1., platen_change_y_K=-2.))
        self.assertEqual(second, dict(first, shoe_source_J=0., platen_source_J=0.))

    def test_split_and_missed_sign(self):
        sample = dict(shoe_source_J=2., platen_source_J=1., storage_J=5.,
                      shoe_mean_K=1., shoe_change_y_K=-1.,
                      platen_mean_K=2., platen_change_y_K=0.)
        bounds = {key:[v,v] for key,v in sample.items()}
        bounds.update(work_J=[3.,3.], shoe_change_y_K=[.5,1.])
        out = compare(sample, bounds, .5)
        self.assertEqual(out["work_J"]["outside"], 0.)
        self.assertEqual(out["shoe_source_J"]["outside"], .5)
        self.assertEqual(out["platen_source_J"]["outside"], -.5)
        self.assertEqual(out["shoe_change_y_K"]["outside"], -1.5)

    def test_frozen_path(self):
        source = Path(__file__).parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(source.read_text())["corrected"]
        # The compact seed omits balance metadata. Supply dummy checks
        # for this frozen-path test only, never claim a mechanical solve.
        for row in rows:
            row["platen"]["rotation_rad"] = [0.]*3
            row["pair_exceeded"] = True
        report = dict(inputs=dict(depth=[1,1], plane=1, plate_plane=1, bins=2,
                                  segment_pulses=True, consistent=True, allocation=1,
                                  cuts_m=[1e-5,2e-5,3e-5], strip_order=1),
                      converged=False, cap_chord=False, weighted=True,
                      reentry=rows[-1]["partner"]["resident"]["reentry"],
                      history=[dict(force_N=[r["force_N"] for r in rows],
                                    rotation_rad=[r["platen"]["rotation_rad"] for r in rows],
                                    pair_exceeded=[r["pair_exceeded"] for r in rows],
                                    updated_N=[1.]*5, update_K=.1, work_J=0.)])
        result = audit(rows, report, resolution=1, divisions=1)
        self.assertFalse(result["converged"])
        self.assertEqual(len(result["comparison"]), 4)
        total = sum(step["work_J"]["value"] for step in result["comparison"])
        self.assertGreater(total, 0.)
        self.assertAlmostEqual(total, result["replay_minus_recorded_J"], delta=1e-16)
        self.assertAlmostEqual(total, result["comparison"][-1]["storage_J"]["value"], delta=1e-16)
        rows[1]["force_N"] = [0.]*3
        with self.assertRaises(ValueError):
            audit(rows, report)
