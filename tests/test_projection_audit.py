from fractions import Fraction as Q
from math import nextafter, inf
import unittest

from os_physics import mesh, thermal_overlap
from os_physics._rational_overlay import projection_audit


class ProjectionAudit(unittest.TestCase):
    def test_tetrahedron(self):
        # One tetrahedron of volume 20, immediately giving G = I + 11'.
        gram = {(i, j): Q(1+(i == j)) for i in range(4) for j in range(4)}
        rhs = [Q(2), Q(1), Q(1), Q(1)]
        for fit in (False, True):
            exact = [1, 0, 0, 0] if fit else [v/5 for v in rhs]
            result = [float(x) for x in exact]
            result[2] += .125
            out = projection_audit((gram, rhs, Q(5)), result, 3, fit, 15., 17.)
            true = max(abs(Q(x)-y) for x, y in zip(result, exact))
            bound = Q(out["nodal_error_upper_K"])
            self.assertTrue(true <= bound < 1)
            if not fit:
                self.assertLess(Q(nextafter(float(bound), -inf)), true)
            delta = sum(map(Q, result))*15-15
            lo, hi = map(Q, out["returned_heat_change_J"])
            self.assertTrue(lo <= delta <= hi)
            self.assertEqual(out["source_account_error_upper_J"], 0)
            self.assertGreaterEqual(Q(out["target_account_error_upper_J"]), abs(2-delta))

    def test_square_range(self):
        for x in (0., 1e-250, 1e250):
            out = projection_audit(({(0, 0): Q(1)}, [Q()], Q()), [x], 1, True, 0., x)
            self.assertGreaterEqual(Q(out["nodal_error_upper_K"]), 5*Q(x))
            self.assertLessEqual(out["nodal_error_upper_K"], 6*x)

    def test_same_mesh(self):
        grid = mesh.solve([1]*3, [1.]*3, "probe")
        values = [float(i*i) for i in range(8)]
        result = thermal_overlap.solve(grid, grid, values, 10, fit=True,
                                       rational_clip=True, exact_moments=True)
        actual = max(abs(v-w) for v, w in zip(values, result["rise_K"]))
        bound = result["projection_audit"]["nodal_error_upper_K"]
        self.assertTrue(actual <= bound < 1e-11)
        self.assertNotIn("projection_audit", thermal_overlap.solve(grid, grid, values, 10))
