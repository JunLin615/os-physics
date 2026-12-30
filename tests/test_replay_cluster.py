from copy import deepcopy
import unittest


from benchmarks.array_layouts import design
from benchmarks.replay_cluster import snapshot, compare


class Cluster(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = snapshot(design())

    def test_rotated_basis_and_changed_sensor(self):
        other = deepcopy(self.data)
        for values in other["projected"].values():
            x, y = values[5:7]
            values[5:7] = [.6*x+.8*y, -.8*x+.6*y]
        report = compare(self.data, other)
        self.assertFalse(report["projections_equal"])
        rows = report["layouts"]
        self.assertEqual(rows["center"]["status"], "rank_deficient")
        for key in ("tip", "split", "all"):
            self.assertLess(max(rows[key]["principal_rad"]), 1e-12)
        other["projected"]["mid_y"][5] += 1
        changed = compare(self.data, other)["layouts"]
        self.assertGreater(max(changed["all"]["principal_rad"]), .001)
        self.assertGreater(abs(changed["tip"]["holdout_error"]["5"]["mid_y"]), .001)

    def test_neighbor_and_coordinate_guard(self):
        other = deepcopy(self.data)
        other["frequency_Hz"][8] = other["frequency_Hz"][7]
        with self.assertRaisesRegex(ValueError, "splits"):
            compare(self.data, other)
        other["case"]["frame"] = "different"
        with self.assertRaisesRegex(ValueError, "identical"):
            compare(self.data, other)
