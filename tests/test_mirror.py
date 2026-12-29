from unittest import TestCase
import numpy as np
from os_physics import solve
from os_physics.mirror import evaluate
from benchmarks.enthalpy import combined


class Mirror(TestCase):
    def test_quadratic(self):
        points = np.array([[0., 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
        edges = [[0, 1], [1, 2], [2, 3], [0, 3], [0, 2]]

        def motion(p):
            x, y, z = p.T
            return np.column_stack((x, y, 1+3*x-4*y+(x-.5)**2))*1e-6

        field = dict(displacement_m=motion(points), mid_edges=edges,
                     mid_displacement_m=motion(points[edges].mean(axis=1)))
        result = evaluate(points, [[0, 1, 2], [0, 2, 3]], field, "z-", 500e-9)
        np.testing.assert_allclose(result["path_gradient"], [6e-6, -8e-6, 0])
        self.assertAlmostEqual(result["piston_m"]*1e6, 2*(.5+1/12))
        self.assertAlmostEqual(result["residual_rms_waves"], 4/np.sqrt(180))

    def test_assembly(self):
        model = combined()
        for order in (1, 2):
            result = solve(dict(model, order=order, mirrors=dict(heater=5e-7, support=5e-7)))
            self.assertAlmostEqual(result["anchors"]["support"]["mirror"]["centered_rms_m"], 0, 14)
            mirror = result["anchors"]["heater"]["mirror"]
            self.assertAlmostEqual(mirror["area_m2"], .0001)
            self.assertGreater(mirror["residual_rms_waves"], 0)
        for mirrors in (dict(junction=1e-6), dict(heater=0)):
            with self.assertRaisesRegex(ValueError, "mirror"):
                solve(dict(model, mirrors=mirrors))
