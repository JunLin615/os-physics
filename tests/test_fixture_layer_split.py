import unittest

from benchmarks.fixture_layer_split import split
from benchmarks.fixture_patch_pulse import redistribute
from test_fixture_front_split import run


class LayerSplit(unittest.TestCase):
    def setUp(self):
        self.coarse = run("thermal_layers", 3)
        self.fine = run("thermal_layers", 7)
        self.fine["counts"][-1] = 2
        for source in (self.coarse, self.fine):
            for key in ("space", "both"):
                row = source["rows"][key]
                row["first_pulse_J"] = redistribute((10, 2, 2), source["transfer_J"]).tolist()
        for trace in self.fine["angle_traces"].values():
            for row in trace:
                row["tilt_nrad"] -= 2

    def check(self, error=0.):
        return split(self.coarse, self.fine, 0., 1., .5, 1., error_nrad=error)

    def test_clock_and_interaction(self):
        for level in self.check()["levels"]:
            for name, value in (("mechanical", -2), ("mechanical_after_thermal", 2),
                                ("interaction", 4)):
                box = level[name]["envelope"]
                self.assertEqual(box["minimum_nrad"], [value]*2)
                self.assertEqual(box["maximum_nrad"], [value]*2)
            self.assertEqual(level["joint"]["envelope"]["maximum_nrad"], [6.5]*2)
        self.assertIsNone(self.check(4)["levels"][0]["interaction"]["sign"])

    def test_require_registered_mesh_and_front(self):
        self.fine["depth"] += 1
        with self.assertRaisesRegex(ValueError, "front"):
            self.check()
        self.fine["depth"] -= 1
        self.fine["counts"][0] *= 2
        with self.assertRaisesRegex(ValueError, "mechanical"):
            self.check()

    def test_failed_or_mismatched_inputs(self):
        self.fine["alpha_per_s"] = 1.
        with self.assertRaisesRegex(ValueError, "damping"):
            self.check()
        self.fine["alpha_per_s"] = 0.
        self.fine["angle_traces"]["time"][1]["time_s"] += .01
        with self.assertRaisesRegex(ValueError, "clocks"):
            self.check()
        self.coarse["rows"]["base"]["first_pulse_J"][0] += 1
        with self.assertRaisesRegex(ValueError, "pulse"):
            self.check()
        self.fine["unresolved"] = "path"
        self.assertEqual(self.check()["unresolved"], [None, "path"])

    def test_front_at_fixed_mesh(self):
        self.fine["depth"] = self.coarse["depth"]+1
        args = self.coarse, self.fine, 0., 1., .5, 1.
        with self.assertRaisesRegex(ValueError, "front"):
            split(*args, front=True)
        self.fine["counts"][-1] = 1
        out = split(*args, front=True)
        self.assertEqual(out["front_depths"], [2, 3])
        for level in out["levels"]:
            self.assertEqual(level["front"]["sign"], -1)
            self.assertEqual(level["front_after_thermal"]["sign"], 1)
            self.assertEqual(level["interaction"]["envelope"]["maximum_nrad"], [4.]*2)
            self.assertEqual(level["thermal_after_front"]["sign"], 1)
        self.fine["depth"] += 1
        with self.assertRaisesRegex(ValueError, "front"):
            split(*args, front=True)
