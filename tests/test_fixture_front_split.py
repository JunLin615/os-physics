from copy import deepcopy
import unittest

from benchmarks.fixture_front_split import split
from benchmarks.fixture_patch_pulse import redistribute
from test_fixture_pulse_exposure import trace


def run(axis, offset):
    out = dict(axis=axis, counts=[1]*4, substeps=1, mass="consistent", stations_m=[],
               depth=2, transfer_J=1.e-7, rows={}, angle_traces={})
    for k in ("base", "space", "time", "both"):
        refined = k in ("space", "both")
        steps = 2 if k in ("time", "both") else 1
        n = 2 if refined and axis == "coupled_layers" else 1
        pulse = redistribute((10, 2, n), out["transfer_J"])
        out["rows"][k] = dict(first_pulse_J=pulse.tolist(), duration_s=4, pulse_steps=steps)
        times = [i*2/steps for i in range(2*steps+1)]
        out["angle_traces"][k] = trace(times, offset if refined else 0, int(refined), 0)
    return out


class FrontSplit(unittest.TestCase):
    def setUp(self):
        self.a = run("front_depth", 21)
        self.b = run("coupled_layers", 1)

    def compare(self, **kwargs):
        return split(self.a, self.b, 0, 1, .5, 1., threshold_nrad=20., **kwargs)

    def test_correlated_clock_cancels_slope(self):
        for level in self.compare()["levels"]:
            self.assertEqual(level["front"]["absolute_contrast"], "above")
            self.assertEqual(level["combined"]["absolute_contrast"], "below")
            layers = level["layers_after_front"]
            self.assertEqual(layers["absolute_contrast"], "unresolved")
            self.assertEqual(layers["envelope"]["minimum_nrad"], [-20., -20.])
            self.assertEqual(layers["envelope"]["maximum_nrad"], [-20., -20.])
            self.assertEqual(layers["sign"], -1)
        self.assertIsNone(self.compare(error_nrad=20)["levels"][0]["layers_after_front"]["sign"])

    def test_incompatible_runs(self):
        original = deepcopy(self.b)
        self.b["angle_traces"]["space"][1]["time_s"] += .01
        with self.assertRaisesRegex(ValueError, "times"):
            self.compare()
        self.b = original
        self.b["rows"]["both"]["first_pulse_J"][0] += 1
        with self.assertRaisesRegex(ValueError, "pulse"):
            self.compare()
        self.a["unresolved"] = "lost branch"
        self.assertEqual(self.compare()["unresolved"], ["lost branch", None])
