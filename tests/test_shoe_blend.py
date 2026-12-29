import unittest

import numpy as np

from benchmarks.shoe_blend import bridge, follow
from benchmarks.shoe_face import equations, study


class Blend(unittest.TestCase):
    def test_constant_temperature(self):
        for f in (0.,.25,1.):
            np.testing.assert_allclose(equations(consistent_fraction=f)(np.full(8,11.),2.5)[0],
                                       equations()(np.full(8,11.),2.5)[0], atol=1e-12)
        with self.assertRaises(ValueError):
            equations(consistent_fraction=-.1)

    def test_returning_branch(self):
        _, partial, full = study()["trials"]
        path = bridge(partial["end_K"],full["end_K"],8)
        self.assertEqual(len(path),9)
        np.testing.assert_allclose(path[-1]["end_K"], full["end_K"], atol=1e-8, rtol=0.)
        self.assertGreater(max(r["consistent_fraction"] for r in path), .32)
        for row in path:
            f = np.clip(row["consistent_fraction"],0.,1.)
            step = equations(consistent_fraction=f)
            residual = step(np.array(row["end_K"])-300, 2.5)[0]
            self.assertLess(max(abs(residual)), 1e-9)

    def test_partial_overshoot(self):
        partial = study()["trials"][1]
        path = follow(partial["end_K"],8)
        self.assertEqual(path[0]["above_bath_K"], 0.)
        self.assertGreater(path[1]["above_bath_K"], .1)
        if "unresolved" in path[-1]:
            self.assertNotIn("end_K", path[-1])
