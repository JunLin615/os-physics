import unittest

from benchmarks.fixture_layer_rate import study
from benchmarks.fixture_patch_pulse import redistribute
from test_fixture_front_split import run
from test_fixture_pulse_exposure import trace


def sweep(n, factor):
    data = run("thermal_layers", 0)
    data["substeps"] = n
    for key, row in data["rows"].items():
        steps = n*(2 if key in ("time", "both") else 1)
        layers = 2 if key in ("space", "both") else 1
        row.update(pulse_steps=steps, first_pulse_J=redistribute(
            (10, 2, layers), data["transfer_J"]).tolist())
        amplitude = {1: 0., 2: 1., 4: 1.+factor}[steps]*(layers-1)
        times = [i*2/steps for i in range(2*steps+1)]
        data["angle_traces"][key] = trace(times, amplitude, 8*amplitude, 0.)
    return data


class LayerRate(unittest.TestCase):
    def test_shared_clock(self):
        for f, expected in ((.4, "below"), (-.4, "below"), (-.6, "above"), (.5, "unresolved")):
            r = study(sweep(1, f), sweep(2, f), [0., 1., .25, 1.])
            self.assertEqual(r["magnitude"], expected)
            self.assertEqual(r["total_steps"], [2, 4, 8])
        r = study(sweep(1, .4), sweep(2, .4), [0., 1., .25, 1.], error_nrad=.3)
        self.assertEqual(r["magnitude"], "unresolved")

    def test_mismatched_repeat(self):
        a, b = sweep(1, .4), sweep(2, .4)
        b["angle_traces"]["base"][0]["tilt_nrad"] += 1.
        with self.assertRaisesRegex(ValueError, "shared middle"):
            study(a, b, [0., 1., .25, 1.])
        b["unresolved"] = "coupling"
        self.assertIn("unresolved", study(a, b, [0., 1., .25, 1.]))
