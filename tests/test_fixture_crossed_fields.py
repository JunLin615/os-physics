from itertools import combinations
import unittest

import numpy as np

from benchmarks.fixture_cross import _contrast, crossed
from benchmarks.fixture_flux import _tetra, _brick
from benchmarks.fixture_local import _sample
from benchmarks.fixture_transfer import SIZE


class CrossedFields(unittest.TestCase):
    def test_quadratic_displacement(self):
        def u(x):
            return np.stack([x[..., 0]*x[..., 1], x[..., 2]**2, 1e-4*x[..., 0]+1e-8], axis=-1)

        point = SIZE*np.array([.19, .31, .78])
        counts = (1, 1, 1)
        for method, grid in (("P1", _tetra), ("Q2", _brick)):
            x = grid(counts, 3)[0]
            motion = dict(displacement_m=u(x))
            if method == "P1":
                pairs = np.array(list(combinations(range(len(x)), 2)))
                motion.update(mid_edges=pairs, mid_displacement_m=u(x[pairs].mean(axis=1)))
            row = _sample(point, counts, method, np.zeros(len(x)), motion)
            np.testing.assert_allclose(row["displacement_m"], u(point), atol=1e-20)

    def test_crossed_dilation(self):
        # Exact affine expansion at 300.1 K without active shoe pressure.
        source = dict(method="P1", thermal=(1, 1, 1), depth=1, thermal_delta_K=[.1]*8)
        result = crossed(source, layers=1, held=True)
        self.assertNotIn("unresolved", result)
        self.assertAlmostEqual(sum(result["normalized_weights"]), 1.)
        for row in result["rows"]:
            u = np.array([sample["displacement_m"] for sample in row["samples"]])
            np.testing.assert_allclose(u, 2e-6*np.array(result["points_m"]), atol=1e-16)
            np.testing.assert_allclose([sample["stress_Pa"] for sample in row["samples"]],
                                       0., atol=1e-3)
        self.assertLess(result["contrasts"]["interaction"]["rms_displacement_m"], 1e-16)

    def test_interaction_before_squaring(self):
        def row(factor):
            return dict(tilt_nrad=factor, samples=[
                dict(delta_K=x, displacement_m=[3*x, 4*x, 0], stress_Pa=np.eye(3)*x)
                for x in [0., factor]])
        diff = _contrast([row(i) for i in [1, 5, 4, 6]], np.array([.75, .25]), [1, -1, -1, 1])
        self.assertEqual(diff["tilt_nrad"], -2)
        self.assertEqual(diff["rms_displacement_m"], 5.)
        self.assertEqual(diff["rms_delta_K"], 1.)
        self.assertAlmostEqual(diff["rms_stress_Pa"], np.sqrt(3))

    def test_unresolved(self):
        result = crossed(dict(unresolved="thermal iteration exhausted"))
        self.assertIn("unresolved", result)
        self.assertNotIn("contrasts", result)
