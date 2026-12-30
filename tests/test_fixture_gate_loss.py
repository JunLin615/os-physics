from copy import deepcopy
import unittest
from unittest.mock import patch

from benchmarks.fixture_gate_loss import compare
from benchmarks.fixture_patch_pulse import cross
from test_fixture_pulse_exposure import trace


class GateLoss(unittest.TestCase):
    @patch("benchmarks.fixture_patch_pulse.study", return_value={})
    @patch("benchmarks.fixture_patch_pulse.compare", return_value=dict(unresolved="solver"))
    def test_all_paths_receive_same_parameters(self, solve, _):
        r = cross("mechanical_layers", alpha_per_s=10., beta_s=.001)
        self.assertIn("unresolved", r)
        self.assertEqual(len(solve.call_args_list), 4)
        for call in solve.call_args_list:
            for key in ("alpha_per_s", "beta_s"):
                self.assertEqual(call.kwargs[key], r[key])
        self.assertIn("unresolved", compare(r, r, 0, 1, 1, .5, 1.5))
        with self.assertRaises(ValueError):
            cross("thermal_plane", beta_s=-1.)

    def test_identical_gate_and_changed_pulse(self):
        values = dict(base=1, space=3, time=4, both=8)
        original = dict(axis="mechanical_layers", counts=[1]*4, mass="consistent", depth=2,
                        transfer_J=1e-7, substeps=1, stations_m=[],
                        rows={k: dict(duration_s=4, pulse_steps=1, first_pulse_J=[1]) for k in values},
                        angle_traces={k: trace([0, 4], v, 0, 0) for k, v in values.items()})
        changed = deepcopy(original)
        changed.update(alpha_per_s=635., beta_s=1e-6)
        changed["angle_traces"]["time"] = trace([0, 4], 6, 0, 0)
        result = compare(original, changed, 0, 2, 1, .5, 1.5)
        self.assertEqual(result["coarse_time"]["zeros"]["zeros"][0]["kind"], "zero_interval")
        for gate in ("fixed", "variable"):
            self.assertEqual(result["fine_time"][gate]["maximum_nrad"], [-2., -2.])
        changed["rows"]["both"]["first_pulse_J"] = [2]
        with self.assertRaises(ValueError):
            compare(original, changed, 0, 2, 1, .5, 1.5)
