import unittest
from unittest.mock import patch

from benchmarks.panel_calibration_grid import PAIRS, contrasts, controls, study


def inputs():
    def record(**grid):
        return dict(timestamp_s=.05, jitter_s=9e-6, clock_s=1e-5, allowance_K=.00025,
                    observations_K={}, fits=[dict(lag_s=.003, wire_J_K=.002,
                                                   depth_contrast=c, **grid) for c in (.51, .49)])
    return [record(ny=64, nz=32), record(ny=80, nz=40),
            record(q2=[16, 40, 16], cells=256), record(q2=[16, 40, 16], cells=512)]


class CalibrationGrid(unittest.TestCase):
    def test_signed_interaction(self):
        rows = {k: dict(root_model_K=v) for k, v in zip(
            PAIRS, [[-3, -2], [3, 4], [-5, -4], [1, 3]], strict=True)}
        result = contrasts(rows)
        self.assertEqual(result["modal_K"], [5, 7])
        self.assertEqual(result["wire_K"], [-3, -1])
        self.assertEqual(result["joint_change_K"], [3, 6])
        self.assertEqual(result["interaction_K"], [-2, 3])
        rows["wire"] = dict(extra_radius_K=[-5, -5], root_upper_unresolved="lost fit")
        result = contrasts(rows)
        self.assertEqual(result["interaction_K"], dict(unresolved=["wire"]))
        self.assertEqual(result["modal_K"], [5, 7])

    def test_reject_confounded_wire_or_clock(self):
        data = inputs()
        for fit in data[-1]["fits"]:
            fit["q2"] = [18, 40, 16]
        with self.assertRaises(ValueError):
            controls(data)
        data = inputs()
        data[1]["clock_s"] *= 2
        with self.assertRaises(ValueError):
            controls(data)

    def test_missing_pulses(self):
        result = study(inputs())
        self.assertEqual(result["differences"]["full"]["interaction_K"]["unresolved"],
                         list(PAIRS))
        self.assertEqual(result["runs"]["both"]["readout"]["unresolved"], "missing pulse")

    def test_refit_every_pair_even_if_reserve_screen_fails(self):
        data = inputs()
        def fit(cal, pair, **options):
            self.assertEqual(cal["tables_K"], [data.index(r) for r in pair])
            self.assertEqual(options["observations_K"], {.02: .391, .06: .453})
            value = sum(cal["tables_K"])
            row = dict(root_model_K=[value, value])
            obs = dict(by_hypothesis=[row, row], together=row)
            return dict(neighborhood=dict(causal=dict(shared_observed_holdout=obs)))

        def screen(pair):
            return dict(tables_K=[data.index(r) for r in pair], unresolved="reserve")

        with patch("benchmarks.panel_calibration_grid.calibrate", side_effect=screen) as mock, \
                patch("benchmarks.panel_calibration_grid.joint", side_effect=fit):
            result = study(data)
        self.assertEqual(mock.call_count, 4)
        self.assertEqual(result["differences"]["together"]["interaction_K"], [0, 0])
        self.assertEqual(result["differences"]["observed_1"]["modal_K"], [1, 1])
        self.assertIn("unresolved", result["differences"]["free"]["wire_K"])
