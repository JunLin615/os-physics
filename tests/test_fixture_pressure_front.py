from copy import deepcopy
import unittest

from benchmarks.fixture_patch_pulse import redistribute
from benchmarks.fixture_pressure_front import band, compare
from test_fixture_front_split import run
from test_fixture_pressure_time import report


class PressureFront(unittest.TestCase):
    def test_uncertainty_band(self):
        a = report(1, 0., 0.)
        pair = [r["traces"]["full"] for r in a["rows"]]
        for r in pair[1]:
            r.update(tilt_nrad=1.03e-6-r["time_s"], tilt_rate_nrad_s=-1.)
        out = band(pair, 0., 1e-6, 1e-6, 1e-8, 1e-14)
        for value, exact in zip(out["possible_s"], (5.2e-7, 5.4e-7)):
            self.assertAlmostEqual(value, exact, delta=1e-14)
        self.assertIn("unresolved", band(pair, 0., 1e-6, 1e-6, 1., 1e-14))

    def test_trace_identity(self):
        a, b = report(1, -1., 0.), report(2, 0., 0.)
        for r in b["rows"]:
            r["traces"]["fixed"] = deepcopy(r["traces"]["full"])
        f = run("thermal_layers", 0.)
        f.update(alpha_per_s=1., beta_s=.1)
        for case, keys in ((a, ("base", "space")), (b, ("time", "both"))):
            for i, key in enumerate(keys):
                f["rows"][key].update(duration_s=6e-6, first_pulse_J=redistribute(
                    (10, 2, i+1), f["transfer_J"]).tolist())
                f["angle_traces"][key] = case["rows"][i]["traces"]["full"]
        fronts = [deepcopy(dict(f, depth=n)) for n in (1, 2, 3)]
        self.assertIn("unresolved", compare(a, b, fronts))
        fronts[1]["angle_traces"]["time"][1]["tilt_rate_nrad_s"] = 1.
        with self.assertRaisesRegex(ValueError, "match"):
            compare(a, b, fronts)
        with self.assertRaisesRegex(ValueError, "adjacent"):
            compare(a, b, fronts[::-1])
