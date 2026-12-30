from itertools import combinations, product
import json
from pathlib import Path
import unittest

from os_physics import solve
from os_physics._refresh_loss import losses


class Loss(unittest.TestCase):
    def test_shared_refresh(self):
        case = json.loads((Path(__file__).resolve().parents[1]/"examples"/"refresh_scan.json").read_text())
        result = solve(dict(case, loss_check=True))
        self.assertEqual(result["witness_losses"], dict(initial_slot=-1,final_slot=0,
                         forced_ticks=[0],minimum_kept_ticks=[0],maximum_lost_count=0))

    def test_joint_choice(self):
        # Both channels must update, and their possible refresh intervals
        # [1,3] and [3,5] can use the same tick. None is compulsory alone.
        result = losses([[0,1],[4,5]], [[0,3],[2,5]],0)
        self.assertEqual(result["forced_ticks"],[])
        self.assertEqual(result["minimum_kept_ticks"],[3])
        self.assertEqual(result["maximum_lost_count"],4)

    def test_all_subsets(self):
        reads = [[-1,0,2,3],[0,1,2,4]]
        subsets = [set(c) for n in range(6) for c in combinations(range(5),n)]
        for values in product(range(3), repeat=4):
            columns = [values,values[::-1]]
            choices = [keep for keep in subsets if all(
                abs(v[i]-v[j])<=1 or any(t[i]<k<=t[j] for k in keep)
                for t,v in zip(reads,columns) for i,j in combinations(range(4),2))]
            out = losses(columns,reads,.5)
            self.assertIn(set(out["minimum_kept_ticks"]),choices)
            self.assertEqual(out["maximum_lost_count"],5-min(map(len,choices)))
            self.assertEqual(out["forced_ticks"],sorted(set.intersection(*choices)))

    def test_incompatible_hold(self):
        with self.assertRaises(ArithmeticError):
            losses([[0,1,2]], [[0,0,0]],.5)
