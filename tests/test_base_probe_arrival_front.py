import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.base_probe_arrival_clock import ARRIVAL, SIDE, reflection, study
from benchmarks.base_probe_arrival import TAU


class Front(unittest.TestCase):
    def test_free_surface_doubles_normal_wave(self):
        self.assertAlmostEqual(SIDE, .004605759528387618)
        self.assertEqual(reflection(np.array([ARRIVAL]))[0], 0.)
        # Integrate the doubled cubic with a fresh zero-state lag.
        generator = np.diag(np.ones(5), 1)
        generator[1, 1:3] = [-1/TAU, 1/TAU]
        for t in (.00457, .0046, .004605):
            check = (expm((t-ARRIVAL)*generator)[0, -1]*2*1.3/.0004)
            self.assertLess(abs(reflection(np.array([t]))[0]-check), 1e-25)
        with self.assertRaises(ValueError):
            reflection(np.array([SIDE]))

    def test_post_gate_and_lateral_cutoff(self):
        post = study(3, 5., 8, front=True, post=True)
        self.assertGreater(post["last_margin_us"], 5.)
        for row in post["rows"]:
            self.assertIn("lower_m", row["windows"][0])
        for shift in (105., 106.):
            result = study(3, shift, 4, front=True)
            for row in result["rows"]:
                self.assertEqual("unresolved" in row["windows"][-1], shift == 106.)
        with self.assertRaises(ValueError):
            study(3, 15., 4, front=True, post=True)
        with self.assertRaises(ValueError):
            study(3, 1., 4, post=True)
