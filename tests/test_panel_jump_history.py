import json
from pathlib import Path
import unittest

import numpy as np
from scipy.optimize import linprog

from os_physics.panel_jump import solve


def example():
    return json.loads((Path(__file__).parents[1]/"studies/panel_jump.json").read_text())


def independent(x, y, i, j, rel, allowance):
    a, b = np.array(x["step_K"]), np.array(y["step_K"])
    p, q = np.array(x["delayed_K"][i]), np.array(y["delayed_K"][j])
    ones = np.ones_like(a)
    rows = np.column_stack((a-p, p, q-b, -q, ones, -ones, 0*ones))
    cap = np.array([[1, -1, 0, 0, 0, 0, -1], [-1, 1, 0, 0, 0, 0, -1],
                    [0, 0, 1, -1, 0, 0, -1], [0, 0, -1, 1, 0, 0, -1]])
    return linprog([0]*6+[1], np.vstack((rows, -rows, cap)),
                   [2*allowance]*(2*len(a))+[0]*4,
                   bounds=[(1-rel, 1+rel)]*4+[x["bias_K"], y["bias_K"], (0, None)])


class History(unittest.TestCase):
    def check(self, data):
        row = solve(**data)
        limits = []
        for pair in row["checks"]:
            x, y = [data["models"][k] for k in pair["models"]]
            i, j = map(data["jump_s"].index, pair["jump_s"])
            lp = independent(x, y, i, j, data["relative"], data["allowance_K"])
            self.assertIn(lp.status, (0, 2))
            if lp.success:
                self.assertAlmostEqual(lp.fun, pair["first_overlap"][0], places=9)
                limits.append(lp.fun)
            else:
                self.assertIsNone(pair["first_overlap"])
        if limits:
            self.assertAlmostEqual(min(limits), row["first_overlap"][0], places=9)
        else:
            self.assertIsNone(row["first_overlap"])
        return row

    def test_study(self):
        data = example()
        self.assertEqual(len(self.check(data)["checks"]), 27)
        data["shared_time"] = True
        shared = self.check(data)
        self.assertEqual(len(shared["checks"]), 9)
        self.assertAlmostEqual(shared["first_overlap"][0], .0105847056852)

    def test_signed(self):
        rng = np.random.default_rng(36)
        for n in (2, 3):
            for _ in range(12):
                def table():
                    return dict(bias_K=[-.001, .002], step_K=rng.normal(1, .08, n).tolist(),
                                delayed_K=[rng.normal(0, 1, n).tolist()])
                self.check(dict(source="synthetic", times_s=list(range(1, n+1)), jump_s=[.25],
                                relative=.1, allowance_K=.001, models=dict(x=table(), y=table()),
                                shared_time=False))

    def test_rejected(self):
        data = example()
        for override in (dict(jump_s=[0, .005, .02]), dict(shared_time=1),
                         dict(allowance_K=-1), dict(times_s=[.1, .02, .005])):
            with self.assertRaises(ValueError):
                solve(**dict(data, **override))
