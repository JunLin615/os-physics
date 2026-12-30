import unittest
import numpy as np

from benchmarks.layer_products import mixed
from benchmarks.layer_rational import grids, affine
from os_physics import thermal_overlap as th


OPTIONS = dict(rational_clip=True, exact_moments=True)


class ExactMoments(unittest.TestCase):
    def test_cross(self):
        _, a, b = next(grids())
        ab = th.operators(a, b, **OPTIONS)
        ba = th.operators(b, a, **OPTIONS)
        matrix = ab["cross_m3"].toarray()
        np.testing.assert_array_equal(matrix, ba["cross_m3"].toarray().T)
        expected = mixed(a, b)
        self.assertEqual(np.count_nonzero(matrix), len(expected))
        for key, value in expected.items():
            self.assertEqual(matrix[key], float(value))
        self.assertTrue(ab["rational_coverage"]["exact_moments"])
        np.testing.assert_allclose(ab["cell_mean"] @ affine(a),
                                   affine(b)[b["tetrahedra"]].mean(axis=1), rtol=1e-15)

    def test_cell_region_identity(self):
        _, a, b = next(grids())
        regions = {str(i): dict(cell=i, barycentric=np.eye(4).tolist())
                   for i in range(len(b["tetrahedra"]))}
        out = th.solve(a, b, affine(a)+2**40, 1., thermal_regions=regions, **OPTIONS)
        for i, row in enumerate(out["thermal_regions"].values()):
            self.assertEqual(row["rise_K"], out["cell_mean_K"][i])
            self.assertEqual(row["variance_K2"], out["cell_variance_K2"][i])

    def test_thermal_stress(self):
        from benchmarks.layer_crossing import crossing_case
        from os_physics import solve
        model, _ = crossing_case(3, False)
        out = solve(dict(model, **OPTIONS))
        self.assertAlmostEqual(out["mechanics"]["stress_extrema"]["global_bands"]
                               ["von_mises_max"]["peak_score_Pa"], 7e6, delta=1e-6)

    def test_reject(self):
        _, a, b = next(grids())
        for spec in (dict(exact_moments=True), dict(rational_clip=True, exact_moments=1)):
            with self.assertRaises(ValueError):
                th.operators(a, b, **spec)
