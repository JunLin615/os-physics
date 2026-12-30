import unittest
from unittest.mock import patch

from benchmarks.fixture_patch_pulse import cross


class FrontAxis(unittest.TestCase):
    @patch("benchmarks.fixture_patch_pulse.study")
    @patch("benchmarks.fixture_patch_pulse.compare")
    def test_front_and_layers_separate(self, solve, study):
        study.side_effect = lambda _, p, n, m, z, **kw: dict(size=(p, n, m, z))

        def path(run, pulse, steps, duration, pulse_steps, front_depth, **kw):
            value = pulse_steps*(front_depth+10*run["size"][-1])
            row = dict(reaction_change_N=value, tilt_change_nrad=value,
                       station_change_K=[value], fixed_path_K=[value], pressure_feedback_K=[0.])
            return dict(pulse_steps=pulse_steps, history=[row]*steps)

        solve.side_effect = path
        for axis, expected in (("front_depth", 4), ("mechanical_layers", 80)):
            with self.subTest(axis=axis):
                result = cross(axis, counts=(1, 1, 1, 2), substeps=4, depth=3)
                self.assertEqual([r["tilt_change_nrad"] for r in result["interaction"]],
                                 [expected]*2)
                self.assertEqual([a.kwargs["front_depth"] for a in solve.call_args_list],
                                 [3, 3, 4, 4] if axis == "front_depth" else [3]*4)
                solve.reset_mock()
        with self.assertRaises(ValueError):
            cross("front_depth", depth=-1)


class PulseContrasts(unittest.TestCase):
    def test_separate_main_effects_before_extrema(self):
        from benchmarks.fixture_gate import slide
        from benchmarks.fixture_gate_width import bounds
        traces = {key: [dict(time_s=t, tilt_nrad=y, tilt_rate_nrad_s=0.) for t in (0, 4)]
                  for key, y in dict(base=1, time=4, space=3, both=5).items()}
        for key, value in dict(interaction=-1, space_at_coarse_time=2, space_at_fine_time=1,
                               time_at_coarse_space=3, time_at_fine_space=2).items():
            for out in (slide(traces, 0, 2, 1, contrast=key),
                        bounds(traces, 0, 2, 1, 2, contrast=key)):
                self.assertEqual(out["minimum_nrad"], [value]*2)
                self.assertEqual(out["maximum_nrad"], [value]*2)
