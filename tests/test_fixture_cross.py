import unittest

import numpy as np

from benchmarks.fixture_common import study


class CrossedDepth(unittest.TestCase):
    def test_nested_bricks(self):
        # Uniform depth bisection preserves every Q2 polynomial on each
        # parent brick. It can cut through the original P1 tetrahedra.
        row = study(layers=1, mechanical_layers=2)
        brick = row["receivers"]["Q2"]
        self.assertLess(brick["interior_error_K"], 1e-12)
        self.assertGreater(row["receivers"]["P1"]["interior_error_K"], 1e-4)
        point, = brick["local"]
        np.testing.assert_allclose(point["thermal"]["gradient_K_m"],
                                   point["mechanical"]["gradient_K_m"], atol=1e-10)
        self.assertAlmostEqual(brick["tilt_nrad"], 20.853756, places=5)

    def test_coarsening(self):
        row = study(layers=2, mechanical_layers=1)
        brick = row["receivers"]["Q2"]
        self.assertGreater(brick["interior_error_K"], .001)
        self.assertAlmostEqual(brick["tilt_nrad"], 19.079301, places=5)
        with self.assertRaises(ValueError):
            study(mechanical_layers=0)
