import unittest

import numpy as np

from os_physics import examples, workflow
from os_physics.ray_monitor import _summary


class Cycle(unittest.TestCase):
    def test_balance_and_gravity(self):
        design = examples.load("workflow/bench_cycle")["inputs"]["design"]
        steps = workflow.solve(**design)["steps"]
        fields = steps["mount"]["fields"]
        rows = fields["result"]["history"]
        self.assertAlmostEqual(sum(r["input_J"] for r in rows), 30)
        last = 0
        for row, reactions in zip(rows, fields["reactions"]):
            self.assertLess(abs(row["imbalance_J"]), 1e-8)
            self.assertAlmostEqual(sum(row["bath_out_W"]),
                                   row["input_W"]-row["stored_J"]/(row["time_s"]-last))
            last = row["time_s"]
            support = np.sum([r["foundation_force_N"] for r in reactions.values()], axis=0)
            np.testing.assert_allclose(support, [0, 0, 2*2700e-6*9.81], atol=1e-8)
        phases = steps["detector"]["fields"]["summary"]["phases"]
        self.assertEqual(phases["cool"]["elapsed_s"], 20)
        self.assertEqual(phases["warm"]["sampled_peak_s"], 1)

    def test_missing_and_dwell(self):
        rows = [dict(index=i, time_s=i, reading_rad=v, detected=v is not None)
                for i, v in enumerate(([0, 0], None, [0, 0]))]
        for i, status in enumerate(("unresolved", "missing_reference")):
            report = _summary(rows, limit_rad=1, dwell_s=1, phases={
                "cycle": dict(start_s=0, end_s=2, reference_s=i)})
            self.assertEqual(report["phases"]["cycle"]["status"], status)
            self.assertIsNone(report["phases"]["cycle"]["elapsed_s"])
