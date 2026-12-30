import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.fixture_orientation import study


def run(x):
    return dict(history=[dict(tilt_nrad=x)], source_delta_K=[x]*56,
                path=dict(mean_normal_Pa=3*x, samples=[dict(delta_K=x,
                          displacement_m=[0., x, 0.], stress_Pa=np.eye(3)*x)]*56))


class Orientation(unittest.TestCase):
    def test_signed_effect_and_stations(self):
        with patch("benchmarks.fixture_trace_holdout.study",
                   side_effect=[run(x) for x in (1, 3, 7, 6)]) as solve:
            result = study(mechanical_plane=2, gradient=True)
        effects = result["effects"]
        np.testing.assert_allclose(effects["interaction"]["rms_stress_Pa"], 3*np.sqrt(3))
        self.assertEqual(effects["interaction"]["tilt_nrad"], -3)
        self.assertEqual(effects["trace"]["tilt_nrad"], 2)
        self.assertEqual(effects["trace_at_reflected"]["tilt_nrad"], -1)
        self.assertEqual(effects["reflection"]["tilt_nrad"], 6)
        self.assertEqual(effects["reflection_at_fine_trace"]["tilt_nrad"], 3)
        for i, call in enumerate(solve.call_args_list):
            self.assertEqual(call.args[3:5], (2, 4))
            self.assertEqual(call.kwargs["cut_plane"], 8)
            self.assertEqual(call.kwargs["trace_plane"], (4, 8)[i%2])
            self.assertEqual(call.kwargs["reverse_z"], bool(i//2))
            np.testing.assert_array_equal(call.kwargs["probes"], result["points_m"])

    def test_lost_direction_and_unsupported_partitions(self):
        with patch("benchmarks.fixture_trace_holdout.study",
                   side_effect=[run(1), run(2), run(3), RuntimeError("lost")]):
            result = study()
        self.assertEqual(result["rows"][-1]["run"]["unresolved"], "lost")
        self.assertEqual(result["effects"]["trace"]["tilt_nrad"], 1)
        self.assertIn("unresolved", result["effects"]["interaction"])
        with patch("benchmarks.fixture_trace_holdout.study", return_value=run(1)) as solve:
            study(trace_plane=1, mechanical_plane=3)
            self.assertEqual(solve.call_args.kwargs["cut_plane"], 12)
        for flags in (dict(trace_plane=0), dict(mechanical_plane=True),
                      dict(mechanical_layers=0), dict(gradient=1)):
            with self.assertRaises(ValueError):
                study(**flags)
