import unittest

import numpy as np

from benchmarks.replay_gap_local import audit
from benchmarks.replay_gap_thermal import audit as thermal


class LocalTransfer(unittest.TestCase):
    def test_virtual_work_and_trace(self):
        rows = audit()["shifts"]
        for key, data in thermal()["contributions"].items():
            row = rows[key]
            self.assertAlmostEqual(data["mean_normal_m"], row["mean_m"], delta=1.e-32)
            self.assertLessEqual(row["min_m"], min(row["nodal_m"]))
            self.assertGreaterEqual(row["max_m"], max(row["nodal_m"]))
        parts = [rows[k]["nodal_m"] for k in ("element", "assembly", "boundary", "solve")]
        np.testing.assert_allclose(np.sum(parts, axis=0), rows["total"]["nodal_m"],
                                   rtol=0, atol=1.e-32)
