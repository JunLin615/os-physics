import unittest

from benchmarks.array_layouts import design
from benchmarks.replay_cluster import snapshot
from benchmarks.replay_leakage import audit, reference
from os_physics.modal_design import solve


class Leakage(unittest.TestCase):
    def test_correlated_channels(self):
        # GLS intercept weights (3/4, 1/4) on these two sensors.
        gain = reference([[2, 1], [1, 4]], [[1], [1]], [[4, 0], [0, 16]], 40)
        self.assertAlmostEqual(float(gain), 5.)

    def test_static_layouts(self):
        case = design()
        record = snapshot(case)
        rows = audit(record, 40)
        refined = audit(record, 70)
        direct = solve(**case)["layouts"]
        self.assertEqual(rows["center"]["status"], "rank_deficient")
        for name in ("tip", "split", "all"):
            self.assertAlmostEqual(rows[name]["gain"], direct[name]["leakage_gain"], places=12)
            self.assertEqual(rows[name]["reference"][:30], refined[name]["reference"][:30])
            self.assertLess(abs(rows[name]["difference"]), 1e-11)
        self.assertLess(float(rows["split"]["reference"]), float(rows["tip"]["reference"]))
        case["ringdown"] = {}
        with self.assertRaisesRegex(ValueError, "static"):
            audit(record)
