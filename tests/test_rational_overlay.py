import unittest

import numpy as np

from benchmarks.layer_rational import affine, grids
from benchmarks.shoe_partner_moments import moments, slab_grid
from os_physics import thermal_overlap
from os_physics._rational_overlay import Overlay


class RationalOverlay(unittest.TestCase):
    def test_ordered_coordinates(self):
        a = slab_grid(3, True, 2)
        b = slab_grid(1, True, 1)
        result = thermal_overlap.operators(a, b, rational_clip=True)
        mean, cross, _ = moments(3, 2, True)
        np.testing.assert_allclose(result["cell_mean"].toarray(), mean, rtol=0, atol=1e-15)
        np.testing.assert_allclose(result["cross_m3"].toarray()/2e-6, cross, rtol=0, atol=1e-15)

    def test_knot_and_ulp(self):
        for name, a, b in grids():
            if name not in ("3", "ulp"):
                continue
            data = thermal_overlap.solve(a, b, affine(a), 1e6, rational_clip=True, fit=True)
            np.testing.assert_allclose(data["rise_K"], affine(b), atol=1e-12, rtol=0)
            self.assertLess(abs(data["difference_J"]), 1e-12)
            audit = data["rational_coverage"]
            self.assertEqual(audit["source_cells"], len(a["tetrahedra"]))
            self.assertEqual(audit["target_cells"], len(b["tetrahedra"]))
            self.assertGreater(audit["min_piece_m3"], 0)
            if name == "ulp":
                self.assertLess(audit["min_piece_m3"], 1e-35)

    def test_missing_or_double_volume(self):
        cell = np.array([[0., 0., 0.], *np.eye(3)])
        audit = Overlay([cell], [cell])
        with self.assertRaises(ArithmeticError):
            audit.check()
        self.assertEqual(len(list(audit.cut(0, 0, cell, cell))), 1)
        self.assertEqual(audit.check()["pieces"], 1)
        list(audit.cut(0, 0, cell, cell))
        with self.assertRaises(ArithmeticError):
            audit.check()

    def test_underflow(self):
        cell = np.array([[0., 0., 0.], *np.eye(3)])*1e-110
        audit = Overlay([cell], [cell])
        with self.assertRaisesRegex(ArithmeticError, "underflows"):
            list(audit.cut(0, 0, cell, cell))

    def test_thermal_loading(self):
        from benchmarks.layer_crossing import crossing_case
        from os_physics import solve
        model, _ = crossing_case(3, False)
        out = solve(dict(model, rational_clip=True))
        self.assertEqual(out["rational_coverage"]["pieces"], 100)
        self.assertAlmostEqual(out["mechanics"]["stress_extrema"]["global_bands"]
                               ["von_mises_max"]["peak_score_Pa"], 7e6, delta=1e-6)

    def test_default(self):
        _, a, b = next(grids())
        self.assertNotIn("rational_coverage", thermal_overlap.operators(a, b))
        with self.assertRaises(ValueError):
            thermal_overlap.operators(a, b, rational_clip=1)
