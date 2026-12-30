import unittest

import numpy as np

from benchmarks.panel_layer_null import compare, common
from benchmarks.panel_layer_pulse import pulse, solve


class LayerNull(unittest.TestCase):
    def test_against_installed_grid(self):
        # Three cells cut the half-layer. Strip limits cut lateral cells too.
        row = compare(12, 7, 4, (2, 4))
        for steps, key in ((2, "first_K"), (4, "second_K")):
            probes = solve(pulse(12, 7, 4, steps))["grid_probes"]
            for j, name in enumerate(("strip", "half")):
                probe = probes[name]
                f = [.5, .5] if not j else [0., 1.]
                self.assertAlmostEqual(np.dot(f, row[key]), probe["windows"][0]["mean_K"]-300., 10)
                self.assertAlmostEqual(np.dot(f, row["grid_K"]),
                                       probe["grid_modal"]["windows"][0]["mean_rise_K"], 10)

    def test_shared_range(self):
        row = compare(64, 20)
        self.assertAlmostEqual(row["outer"], .32543586, 6)
        other = compare(128, 20)
        self.assertIsNone(common([row, other], 1.))
        result = common([row, other], 10.)
        self.assertTrue(all(abs(r["change_uK"]) <= 10. for r in result["checks"]))
        for w in result["range"]:
            self.assertAlmostEqual(max(abs(np.dot([1-w, w], r["change_uK"]))
                                       for r in (row, other)), 10.)

    def test_unresolved_zone(self):
        row = compare(8, 10, 8)
        self.assertEqual(row["status"], "constant")
        self.assertIsNone(common([row], 0.))
        self.assertEqual(common([row], 1e6)["range"], [0., 1.])
        with self.assertRaises(ValueError):
            common([row, dict(row, steps=[1, 2])], 1e6)
        with self.assertRaises(ValueError):
            compare(9, 5, 8)
