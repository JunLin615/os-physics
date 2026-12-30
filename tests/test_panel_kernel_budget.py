from copy import deepcopy
import unittest

from benchmarks.panel_clock import scan
from benchmarks.panel_hull import table
from benchmarks.panel_kernel_budget import study


def record():
    fit = dict(joint=dict(feasible=True, bias_K=[0., 0.]))
    data = table(fit, [.1], [.01, .02], [.04995, .05005], [.003, .00301],
                 rise=lambda f, t: 20*t)
    hypotheses = [dict(wire_J_K=.002, depth_contrast=c, lag_s=.003) for c in (0., .5)]
    return scan(dict(tables={"0": data, "1": dict(data, bias_K=[.001, .001])},
                     times_s=[.1], jump_edges_s=[.01, .02], cells=1,
                     failed={}, excluded=[], hypotheses=hypotheses, observations_K={},
                     calibration_allowance_K=.00025), .00001, relative=0., allowance=0.)


class KernelBudget(unittest.TestCase):
    def test_error_budget_and_bias(self):
        a = record()
        baseline = a["checks"][0]["lower_gap_K"][0]
        a["checks"][0]["lower_gap_K"] = [1., 1.]  # Must recompute from weights.
        b = deepcopy(a)
        b["tables"]["1"] = deepcopy(b["tables"]["1"])
        b["tables"]["1"]["rows"][1]["stop"][0][0] += .0001
        b["tables"]["1"]["bias_K"][0] = .0009
        result = study(a, b)
        self.assertEqual(result["budgets"][1]["witness"]["kind"], "stop")
        self.assertAlmostEqual(result["checks"][0]["lower_gap_K"][0], baseline-.0003)
        self.assertFalse(result["remaining"])
        b["tables"]["1"]["rows"][1]["stop"][0][0] += .001
        self.assertEqual(study(a, b)["remaining"], [0])

    def test_mismatch_or_missing(self):
        a = record()
        for b in (dict(a, failed={2: "failed"}), dict(a, clock_s=.1), dict(a, checks=[])):
            with self.assertRaises(ValueError):
                study(b, a)
        b = deepcopy(a)
        b["hypotheses"][1]["depth_contrast"] = -.5
        with self.assertRaises(ValueError):
            study(a, b)
