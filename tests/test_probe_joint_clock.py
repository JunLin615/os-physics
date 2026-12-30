import unittest

from benchmarks.probe_joint_clock import request
from os_physics.probe_step import solve


class JointClock(unittest.TestCase):
    def test_separate_offsets_do_not_prove_shared_compatibility(self):
        case = request(.00005)
        self.assertTrue(solve(case)["excluded"])
        companion, = case["options"].pop("companions")
        case["options"]["shifts"] = [0., 0.]
        self.assertTrue(solve(case)["feasible_witness"])
        case["record"] = companion.pop("record")
        case["options"].update(companion, shifts=[.00005]*2)
        self.assertTrue(solve(case)["feasible_witness"])

    def test_common_point_and_validation(self):
        case = request()
        case["options"]["levels"] = 0
        row, = solve(case)["retained"]
        point, = row["points"]
        self.assertEqual(point["shift_s"], "0")
        self.assertEqual(len(point["runs"]), 2)
        case["options"]["companions"][0]["weight"] = .5
        with self.assertRaises(ValueError):
            solve(case)
