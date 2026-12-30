from fractions import Fraction as Q
import json
from pathlib import Path
import unittest

from os_physics import solve
from os_physics.stop_motion import solve as motion
from os_physics.stop_reach import solve as reach


class Reach(unittest.TestCase):
    def test_joint_exclusion(self):
        case = json.loads((Path(__file__).parents[1]/"examples/stop_reach.json").read_text())
        out = solve(case)
        self.assertEqual(out["status"], "infeasible")
        self.assertEqual([x["status"] for x in out["nodes"][1:]], ["feasible"]*5)
        terms = out["nodes"][0]["combination"]
        self.assertEqual({x["interval"] for x in terms}, {0, 1})
        self.assertTrue(all(Q(x["weight"]) > 0 for x in terms))
        self.assertGreater(Q(out["nodes"][0]["normalized_margin"]), 0)
        inputs = {k: v for k, v in case.items() if k not in ("metadata", "kind")}
        # Velocity alone cannot detect the incompatible positions.
        motion(1., 1., **inputs, shared_velocity=True, panels=1)
        for i in (0, 1):
            sub = {k: v[i:i+(1 if k == "acceleration_m_s2" else 2)] for k, v in inputs.items()}
            self.assertEqual(reach(**sub)["status"], "feasible")

    def test_curved_bound(self):
        # With u=0, w=.5, J=1, the largest attainable mean is 7/16.
        def run(end, rounds=12):
            return reach([0, 1, 2], [[0]*6, [.5]*6, [end]*6], [[0]*6]*3, [[1]*6]*2,
                         node_error_m=[[0]*6, [.25]*6, [0]*6],
                         velocity_error_m_s=[[0]*6, [.5]*6, [0]*6], rounds=rounds)
        self.assertEqual(run(15/16, 1)["status"], "unresolved")
        out = run(15/16)
        self.assertEqual(out["status"], "infeasible")
        self.assertTrue(any(Q(x["slope"]) for x in out["nodes"][0]["combination"]))
        valid = run(7/8)
        self.assertEqual(valid["status"], "feasible")
        self.assertEqual(valid["nodes"][0]["penetration_m"][1], "7/16")
        self.assertEqual(valid["nodes"][0]["velocity_m_s"][1], "1/2")

    def test_zero_limit(self):
        v = [[1]*6]*3
        x = [[0]*6, [.25]*6, [1]*6]
        a = [[0]*6]*2
        self.assertEqual(reach([0, .25, 1], x, v, a)["status"], "feasible")
        x[1][3] += 2**-50
        self.assertEqual(reach([0, .25, 1], x, v, a)["status"], "infeasible")
        with self.assertRaises(ValueError):
            reach([0, .25, 1], x, v, a, rounds=0)

    def test_jump(self):
        data = reach([0, 1], [[0]*6, [1]*6], [[0]*6, [2]*6], [[1]*6])
        self.assertEqual(data["status"], "infeasible")
        self.assertEqual(data["nodes"][0]["combination"][0]["kind"], "jump")
