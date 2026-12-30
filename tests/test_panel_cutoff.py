import unittest
from unittest.mock import patch

from benchmarks.panel_cutoff import refine


class Cutoff(unittest.TestCase):
    @patch("benchmarks.panel_cutoff.direct_rise")
    @patch("benchmarks.panel_jitter.direct_rise")
    def test_correlated_cut(self, base, extra):
        # Linear steps give pulses min(t, cutoff). A known offset
        # between models can be hidden by different cutoff choices.
        base.side_effect = extra.side_effect = lambda fit, t: t
        fits = [dict(lag_s=0., joint=dict(feasible=True, bias_K=[0., 0.]))]*2
        args = fits, ["model_0", "model_1"], [3., 4.], [[.1, .2], [.1, .2]], 2.
        result = refine(*args, jitter=.5, budget=1)
        self.assertEqual(len(result["remaining"]), 4)
        self.assertFalse(result["separated"])
        result = refine(*args, jitter=.5, levels=2)
        self.assertFalse(result["separated"])
        self.assertGreater(result["separated_leaves"], 0)
        self.assertAlmostEqual(sum((b-a)*(d-c) for r in result["history"] if not r.get("split")
                                   for (a,b),(c,d) in [r["cutoff_s"]]), 1.)
        self.assertTrue(any(r["limit"] == "levels" for r in result["remaining"]))
        fits[1] = dict(lag_s=0., joint=dict(feasible=True, bias_K=[2., 2.]))
        self.assertTrue(refine(*args, jitter=.5)["separated"])
        with self.assertRaises(ValueError):
            refine(*args, jitter=.5, levels=-1)
