"""Window registration and nonadditive heat-grid changes."""
import unittest

import numpy as np

from benchmarks.bow_heat_axes import case, contrasts, readings
from os_physics import solve


class Axes(unittest.TestCase):
    def test_mixed(self):
        def row(value):
            return dict(window_us=[0., 1.], top_contrast_K=value,
                        feedback_rad=-value, lateral_rad=2*value)
        a, b, c, d = map(row, (3, 4, 6, 5))
        out, = contrasts([a], [b], [c], [d])
        self.assertEqual(out["top_contrast_K"], dict(x=1, y=3, mixed=-2))
        self.assertEqual(out["feedback_rad"], dict(x=-1, y=-3, mixed=2))
        self.assertEqual(out["lateral_rad"], dict(x=2, y=6, mixed=-4))
        with self.assertRaises(ValueError):
            list(contrasts([a], [b], [c], []))
        with self.assertRaises(ValueError):
            list(contrasts([a], [b], [c], [dict(d, window_us=[1., 2.])]))

    def test_holdout(self):
        model = case(2, 1)
        spec = model["switch"]
        self.assertEqual(spec["grid"]["heat_cells"], [2, 1, 3])
        self.assertEqual(spec["duration_us"], spec["ends_us"][-2])
        # Fast independent check of the time integral against one long exposure.
        spec["grid"].update(cells=1, order=2, heat_order=1)
        spec.update(duration_us=.05, ends_us=[.025, .05, .075])
        run = solve(model)["switch"]
        windows = list(readings(run))
        self.assertEqual(windows[-1]["window_us"], [.05, .075])
        spec["ends_us"] = [.075]
        combined, = readings(solve(model)["switch"])
        for key, atol in (("top_contrast_K", 1e-10), ("feedback_rad", 1e-14),
                          ("lateral_rad", 1e-14)):
            self.assertGreater(abs(combined[key]), atol)
            np.testing.assert_allclose(np.mean([x[key] for x in windows]),
                                       combined[key], rtol=0, atol=atol)
