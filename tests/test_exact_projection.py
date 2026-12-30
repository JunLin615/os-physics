from fractions import Fraction as Q
import unittest
from unittest.mock import patch

from os_physics import mesh, thermal_overlap
from os_physics._rational_overlay import _eliminate, project


OPTIONS = dict(rational_clip=True, exact_moments=True, exact_projection=True)


class ExactProjection(unittest.TestCase):
    def test_fill(self):
        # Two off-diagonal neighbors of the first pivot require a new entry.
        rows = [[4, 1, 2], [1, 2, 0], [2, 0, 3]]
        matrix = {(i, j): Q(x) for i, row in enumerate(rows) for j, x in enumerate(row) if x}
        x = [Q(1, 3), Q(-1, 5), Q(2, 7)]
        rhs = [sum(v*w for v, w in zip(row, x)) for row in rows]
        self.assertEqual(_eliminate(matrix, rhs), x)
        self.assertEqual(_eliminate(matrix, rhs), x)

    def test_identity(self):
        g = mesh.solve([1]*3, [1.]*3, "probe")
        values = [1e-20, 0., 4., -3., .1, .4, .9, 2.]
        with patch.object(thermal_overlap, "spsolve", side_effect=AssertionError):
            result = thermal_overlap.solve(g, g, values, 1e6, fit=True, **OPTIONS)
        self.assertEqual(result["rise_K"], values)
        self.assertEqual(result["difference_J"], 0)
        audit = result["projection_audit"]
        self.assertEqual(audit["nodal_error_upper_K"], 0)
        self.assertEqual(audit["returned_heat_change_J"], [0, 0])
        self.assertTrue(audit["exact_projection"])

    def test_lumping(self):
        g = mesh.solve([1]*3, [1.]*3, "probe")
        result = thermal_overlap.solve(g, g, [2.]*8, 3, **OPTIONS)
        self.assertEqual(result["rise_K"], [2.]*8)
        self.assertEqual(result["source_J"], 6)
        for opts in (dict(exact_projection=True), dict(OPTIONS, exact_projection=1)):
            with self.assertRaises(ValueError):
                thermal_overlap.solve(g, g, [2.]*8, 3, **opts)

    def test_underflow(self):
        tiny = Q(1, 2**1075)
        for fit in (False, True):
            with self.assertRaisesRegex(ArithmeticError, "temperature"):
                project(({(0, 0): Q(1)}, [tiny], tiny), 1, fit)
            with self.assertRaisesRegex(ArithmeticError, "source heat"):
                project(({(0, 0): tiny}, [tiny], tiny), 1, fit)
