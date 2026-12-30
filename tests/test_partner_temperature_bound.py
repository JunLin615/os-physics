import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.shoe_partner_face import piece_range
from benchmarks.shoe_partner_temperature_bound import node_ranges, study


class TemperatureBound(unittest.TestCase):
    def test_batch_against_scalar_intersections(self):
        rng = np.random.default_rng(15)
        rows = []
        reference = []
        for i in range(260):
            c = rng.dirichlet(np.ones(3))
            width = rng.random(3)*.05
            mean = dict(centre=c, radius=width*.1)
            p = dict(nodes=[0, 1, 3] if i%2 else [0, 3, 2], centre=c, radius=width)
            work = rng.uniform(.001, .01)
            rows.append((i%2, work, dict(p, mean=dict(direction_bound=mean))))
            reference.append((i%2, work, dict(p, mean=mean)))
        gain = rng.normal(size=(25, 3, 16))
        np.testing.assert_allclose(node_ranges(rows, 3, gain),
                                   piece_range(reference, 3, gain, weighted=True), atol=1e-14)

    def test_direct_temperatures(self):
        path = Path(__file__).resolve().parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(path.read_text())["corrected"]
        settings = dict(bins=2, plane=1, plate_plane=1, depth=(1, 1), strip_order=1)
        for reference in [1, 2]:
            r = study(rows, reference=reference, allocation=1, **settings)
            self.assertLess(r["forward_difference_K"], 1e-14)
            self.assertEqual(r["history"][0]["norm_K"], [0., 0.])
            self.assertGreater(r["maximum_K"][1], 0.)
            changes = max(h["reference_change_K"] for h in r["history"])
            if reference == 1:
                self.assertEqual(changes, 0.)
            else:
                self.assertGreater(changes, 0.)
        with self.assertRaises(ValueError):
            study(rows, reference=True, allocation=1, **settings)
