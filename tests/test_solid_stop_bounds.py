import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.stop_strip import strip
from os_physics import solve, stop_bounds


class SolidStopBounds(unittest.TestCase):
    def test_missed_strip_on_both_orders(self):
        for order in (1, 2):
            model = strip(0, order)
            model["stops"][0]["normal"] = [3, 0, 0]
            nominal = solve(model)
            checked = solve(dict(model, stop_bounds_depth=1))
            record, = checked["stop_resultants"]
            bounds = record.pop("bounds")
            self.assertEqual(checked, nominal)
            self.assertEqual(record["normal_force_N"], 0.)
            np.testing.assert_allclose(bounds["normal_force_N"], -4.)
            np.testing.assert_allclose(bounds["active_area_m2"], 4.e-6)
            np.testing.assert_allclose(bounds["energy_J"], 4.*4.e-7/3)
            np.testing.assert_allclose(bounds["moment_Nm"], [[0., -.02, 4*(.01-.0004/3)]]*2)

    def test_interior_disk_with_permuted_midpoints(self):
        case = json.loads((Path(__file__).parents[1]/"examples/stop_bounds.json").read_text())
        x = np.array([[0., 0., 0.], [.01, 0., 0.], [0., .01, 0.]])
        v = np.outer(case["penetration_m"], [0., 0., 1.])
        fields = dict(displacement_m=v[:3], mid_edges=[[2, 0], [1, 0], [1, 2]],
                      mid_displacement_m=v[[5, 3, 4]])
        stop = dict(gap_m=0., faces=[[1, 0, 2]], stiffness_N_m3=1.e12, normal=[0., 0., 3.])
        result = stop_bounds._audit(x, fields, stop, 7)
        exact = .005*np.pi
        for key, values in (("force_N", [0., 0., -exact]),
                            ("moment_Nm", [-.003*exact, .003*exact, 0.])):
            lo, hi = np.array(result[key])
            self.assertTrue(np.all(lo <= values))
            self.assertTrue(np.all(hi >= values))
            self.assertLess((hi-lo).max(), 3.e-6)

    def test_invalid_bounds(self):
        model = strip(0)
        for depth in (True, -1, .5):
            with self.assertRaisesRegex(ValueError, "stop_bounds_depth"):
                solve(dict(model, stop_bounds_depth=depth))
        del model["stops"][0]["gap_m"]
        with self.assertRaisesRegex(ValueError, "unilateral"):
            solve(dict(model, stop_bounds_depth=2))
