import unittest
from unittest.mock import patch

from benchmarks.fixture_initial_paths import check, split


class InitialPaths(unittest.TestCase):
    def test_signed_interaction(self):
        def path(x):
            return [dict(time_s=t, tilt_nrad=x*t, tilt_rate_nrad_s=x) for t in (0., 1.)]
        parts = split(path(3.), path(5.), path(2.), path(-2.))
        for key, value in dict(motion=2., thermal=-1., interaction=-6., total=-5.).items():
            self.assertEqual(parts[key], path(value))

    def test_reject_bad_stopping_or_window(self):
        for kw in (dict(dynamic_N=0.), dict(initial_N=[1.]), dict(substeps=0),
                   dict(depth=-1), dict(gate=(0., 7.e-6))):
            with self.assertRaises(ValueError):
                check(**kw)

    @patch("benchmarks.fixture_initial_paths.study", return_value=dict(unresolved="no static root"))
    def test_keep_failed_preparation(self, study):
        report = check()
        self.assertIn("unresolved", report)
        self.assertEqual(report["rows"][1]["unresolved"], "no static root")

    @patch("benchmarks.fixture_initial_paths.study", return_value={})
    @patch("benchmarks.fixture_initial_paths.compare")
    @patch("benchmarks.fixture_initial_paths.replay")
    def test_cross_every_path_and_keep_replay_error(self, replay, compare, study):
        def trace(t, val):
            return dict(time_s=t, tilt_nrad=val, tilt_rate_nrad_s=0.)

        def live(run, pulse, steps, duration, **kw):
            import numpy as np
            n = int(run["tolerance_N"] > 1.e-10)
            history = [dict(trace(i*3.e-6, 0.), initial_contact={}) for i in range(3)]
            kw["control"].update(initial=np.zeros(1), baseline=history, perturbed=history,
                                 base=[np.array([n])]*2, full=[np.array([3*n])]*2)
            return {}

        def motion(run, fields, dt, *args):
            n = int(run["tolerance_N"] > 1.e-10)
            return [trace(i*dt, n+float(f[0])*(1+n)) for i, f in enumerate(fields)]

        compare.side_effect = live
        replay.side_effect = motion
        result = check(substeps=1, gate=(3.e-6, 6.e-6))
        self.assertEqual(replay.call_count, 16)
        row = result["rows"][0]
        self.assertEqual(row["replay_discrepancy"]["full"][1][1]["tilt_nrad"], -7.)
        for key, value in dict(motion=0., thermal=2., interaction=2., total=4.).items():
            self.assertEqual(row["windows"]["contrast"][key]["mean_nrad"], value)
            self.assertEqual(result["layer_difference"][key]["mean_nrad"], 0.)
