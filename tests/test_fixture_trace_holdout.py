import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.fixture_feedback import study
from benchmarks.fixture_trace_holdout import compare


class CommonCuts(unittest.TestCase):
    def test_fixed_partition_and_signed_flux(self):
        for cut in (2, 4):
            run = study("P1", trilinear=True, heater_W=1.e-5, cut_plane=cut,
                        mechanical_cooling=True, adjoint=True, trace_plane=2, max_steps=1)
            self.assertEqual(run["common_plane"], cut)
            self.assertIn("unresolved", run)
            self.assertAlmostEqual(run["heater_W"], 1.e-5)
            np.testing.assert_allclose(run["heater_moment_Wm"], [1.e-5*.02*2/3, 4.e-8, 0.])
            self.assertLess(abs(run["frozen"]["adjoint"]["power_error_W"]), 1.e-14)

    def test_cut_count(self):
        for flags in (dict(cut_plane=0), dict(cut_plane=6), dict(trace_planes=[3]),
                      dict(trace_planes=[True]), dict(trace_planes=[-1])):
            with self.assertRaises(ValueError):
                list(compare(**flags))
        with self.assertRaises(ValueError):
            study(cut_plane=0)

    def test_partial_failure_keeps_other_runs(self):
        with patch("benchmarks.fixture_trace_holdout.study",
                   side_effect=[RuntimeError("lost"), {}, {}]) as solve:
            rows = list(compare(gradient=True))
        self.assertEqual(rows[0]["run"]["unresolved"], "lost")
        self.assertEqual([r["trace_plane"] for r in rows], [0, 4, 8])
        self.assertEqual([r["run"] for r in rows[1:]], [{}, {}])
        for call in solve.call_args_list:
            self.assertEqual(call.kwargs["cut_plane"], 8)
            seed = call.kwargs["initial_delta_K"]
            self.assertAlmostEqual(min(seed), -.1)
            self.assertAlmostEqual(max(seed), .1)
