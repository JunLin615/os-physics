import unittest

import numpy as np

from benchmarks.feedback_solid_ramp import cycle, release, scan, integrate


class PowerCycle(unittest.TestCase):
    def test_ramp_exact_and_split(self):
        def run(initial, duration, scales):
            return integrate(initial, np.eye(1), np.eye(1), lambda x: np.ones(1),
                             duration, 2, scales=scales)
        full, info = run(np.zeros(1), 1., (0., 1.))
        first, _ = run(np.zeros(1), .5, (0., .5))
        second, _ = run(first, .5, (.5, 1.))
        self.assertAlmostEqual(full[0], np.exp(-1.))
        self.assertAlmostEqual(full[0], second[0])
        self.assertAlmostEqual(info["input_J"], .5)
        self.assertLess(info["max_nodal_defect_J"], 1e-13)
        with self.assertRaises(ValueError):
            run(np.zeros(1), 1., (1., -1.))

    def test_same_power_different_histories(self):
        result = release(scan(4, 4, 3, (8., 9.)), 3.1, skew=0.)["released"]
        held, missing = cycle(result, [3.1], .0002, [4], [0, 1])["paths"]
        self.assertIn("unresolved", missing)
        self.assertLess(held["legs"][0]["distance_K"][0], 1e-8)
        ramp, = cycle(result, [3.3, 3.1], .0002, [4], [0])["paths"]
        self.assertNotIn("distance_K", ramp["legs"][0])
        self.assertGreater(ramp["legs"][1]["distance_K"][0], .001)
