import io
import json
import unittest
from unittest.mock import patch

from benchmarks.panel_probe_step import synthetic
from benchmarks.panel_variable_windows import synthetic as variable
from os_physics import probe_step


class ProbeCLI(unittest.TestCase):
    def test_six_installed_calls_match_json(self):
        for name, record, opts in (
            ("infer", synthetic(), {}),
            ("infer_window", synthetic(), dict(delay_s=[0, .001], width_s=[0, .002])),
            ("fit_paths", synthetic(), dict(mean_s=.003, spread_s=[.001]*2, weight=[.75]*2)),
            ("cover_paths", synthetic(), dict(mean_s=.003, levels=0)),
            ("fit_windows", variable(), dict(mean_s=.003, spread_s=.001, weight=.75)),
            ("cover_shift", variable(), dict(mean_s=.0031, spread_s=.001, weight=.75, levels=1)),
        ):
            with self.subTest(name=name):
                req = dict(operation=name, record=record, options=opts)
                with patch("sys.stdin", io.StringIO(json.dumps(req))), patch(
                        "sys.stdout", new_callable=io.StringIO) as output:
                    probe_step.main(["-"])
                self.assertEqual(json.loads(output.getvalue()), json.loads(json.dumps(probe_step.solve(req))))

    def test_wrong_timing_and_invalid_input(self):
        with self.assertRaises(ValueError):
            probe_step.solve(dict(operation="fit_windows", record=synthetic()))
        with self.assertRaises(ValueError):
            probe_step.solve(dict(operation="infer", record=dict(synthetic(), error_K=True)))
        with patch("sys.stdin", io.StringIO("{}")), patch("sys.stderr", io.StringIO()):
            with self.assertRaises(SystemExit) as failure:
                probe_step.main([])
        self.assertEqual(failure.exception.code, 2)
