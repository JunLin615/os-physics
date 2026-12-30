import unittest

from benchmarks.fixture_layer_plane import compare
from benchmarks.fixture_patch_pulse import redistribute
from test_fixture_front_split import run


class LayerPlane(unittest.TestCase):
    def setUp(self):
        self.runs = []
        for p, q, offset in ((1, 1, 4), (2, 1, 5), (1, 2, 6), (2, 2, 10)):
            source = run("thermal_layers", offset)
            source["counts"] = [p, 1, q, 1]
            for key, row in source["rows"].items():
                layers = 2 if key in ("space", "both") else 1
                row["first_pulse_J"] = redistribute((10*p, 2*p, layers), source["transfer_J"]).tolist()
                for item in source["angle_traces"][key]:
                    item["tilt_nrad"] += p*q
            self.runs.append(source)

    def check(self):
        return compare(self.runs, 0., 1., .5, 1.)

    def test_same_clock_three_axes(self):
        for level in self.check()["levels"]:
            for key, mixed in (("planes_original", 1), ("planes_doubled", 4),
                               ("planes_on_layer_contrast", 3)):
                box = level[key]["interaction"]["envelope"]
                self.assertEqual(box["minimum_nrad"], [mixed]*2)
                self.assertEqual(box["maximum_nrad"], [mixed]*2)
            box = level["layer_contrast"]["joint"]["envelope"]
            self.assertEqual(box["maximum_nrad"], [11.5]*2)

    def test_small_interaction_beneath_large_common_term(self):
        # Rounding each layer difference to binary64 would lose the added unit.
        for index, source in enumerate(self.runs):
            for key, rows in source["angle_traces"].items():
                for row in rows:
                    row["tilt_nrad"] = (2.**60 if key in ("space", "both")
                                        else float(index == 3))
                    row["tilt_rate_nrad_s"] = 0.
        for level in self.check()["levels"]:
            effect = level["planes_on_layer_contrast"]["interaction"]
            self.assertEqual(effect["envelope"]["minimum_nrad"], [-1.]*2)
            self.assertEqual(effect["sign"], -1)

    def test_registration_and_unresolved(self):
        self.runs[1], self.runs[2] = self.runs[2], self.runs[1]
        with self.assertRaisesRegex(ValueError, "plane meshes"):
            self.check()
        self.runs[1], self.runs[2] = self.runs[2], self.runs[1]
        self.runs[3]["rows"]["both"]["first_pulse_J"][0] += 1.
        with self.assertRaisesRegex(ValueError, "heat pulse"):
            self.check()
        self.runs[3]["unresolved"] = "coupling"
        self.assertEqual(self.check()["unresolved"], [None, None, None, "coupling"])
