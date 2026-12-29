import json
import unittest

import numpy as np

from benchmarks.remesh_panels import block, case, compare
from os_physics.gmsh import transfer_panels
from os_physics import solve


class Folded(unittest.TestCase):
    def test_affine_temperature_and_stress(self):
        for n in (2, 4):
            row = compare(n, 2)
            self.assertLess(row["temperature_error_K"], 1e-9)
            self.assertLess(row["stress_error_Pa"], 1e-3)
            self.assertLess(row["displacement_error_m"], 1e-15)
        self.assertGreater(compare(2, 1)["stress_error_Pa"], 1e6)

    def test_edge_and_replay(self):
        model = json.loads(json.dumps(case(), allow_nan=False))
        out = solve(model)
        s = model["structure"]
        x = np.array(s["nodes_m"])
        np.testing.assert_allclose(np.asarray(out["applied_power_W"]) @ x,
                                   [.01, -.005, .0025], atol=1e-14)
        edges = s["midpoint_loads_N"]
        self.assertEqual(len(edges), len({tuple(pair) for pair, _ in edges}))
        # One triangle per side of the x+,y+ crease. Each midpoint gets A/3.
        shared = [f for pair, f in edges if np.all(x[pair, :2] == .01)]
        np.testing.assert_allclose(shared, np.tile([2e6, -1e6, 0], (2, 1))*.005**2/6)

    def test_missing_and_duplicate(self):
        a, b = block(2, 2), block(3, 3)
        panels = {"x+": dict(flux_W_m2=[1]*27)}
        b["faces"]["x+"].pop()
        with self.assertRaisesRegex(ValueError, "coverage"):
            transfer_panels(a, b, panels)
        row = transfer_panels(a, b, panels, quadratic=True, require_full=False)
        self.assertAlmostEqual(row["coverage"]["x+"]["uncovered_W"], .01**2/18)
        panels["extra"] = panels["x+"]
        a["faces"]["extra"] = a["faces"]["x+"]
        with self.assertRaisesRegex(ValueError, "repeated"):
            transfer_panels(a, b, panels)
