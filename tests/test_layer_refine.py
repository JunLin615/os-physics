import unittest
import numpy as np

from benchmarks.layer_brick import fitted
from benchmarks.layer_taper_work import readings
from benchmarks.layer_refine import study


class JointFitted(unittest.TestCase):
    def test_uneven_cold(self):
        joint = .009
        axes = [np.array([0., .002, joint, .02]), np.array([0., .0025, .005, .01]),
                np.array([0., .001, .0025, .005, .01])]
        state = fitted(axes, False, joint)
        np.testing.assert_allclose(state[6], [[315, 0, 0], [-315, 0, 0]], atol=1e-9)
        for row in readings(state).values():
            self.assertTrue(row["exact_trace"])
            for key in ("weak_Pa", "direct_Pa"):
                self.assertLess(abs(row[key]), 1e-4)
        with self.assertRaises(ValueError):
            fitted(axes, True, .01)

    def test_hot(self):
        result = study(0)
        self.assertLess(result["joint_imbalance_N"], 1e-9)
        self.assertLess(result["residual_N"], 1e-9)
        corner = result["readings"]["d11-00"]
        self.assertLess(corner["weak_Pa"], corner["direct_Pa"])
        self.assertLess(corner["direct_Pa"], 0.)
        for args in ((-1,), (0, 10000)):
            with self.assertRaises(ValueError):
                study(*args)
