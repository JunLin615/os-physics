import unittest

import numpy as np

from benchmarks.solid_gauge import case
from os_physics.patch_motion import strain


class GaugeSampling(unittest.TestCase):
    def test_rate_break_is_not_a_sample(self):
        result = strain(**case(), pose=True, clock_pairs_s=[[0,0],[.5,.75],[1,1]],
                        frequencies_Hz=[0,.5,1])
        dc, half, full = result["sampling"]
        self.assertEqual(dc["local_worst_mean_error"], 0.)
        self.assertEqual(len(result["times_s"]), 3)
        # At half a cycle the original phasors are -i and +i.
        np.testing.assert_allclose(half["local_mean_gain"], [0,-.25], atol=1e-15)
        self.assertAlmostEqual(half["worst_clock_difference"], .25)
        self.assertAlmostEqual(half["local_worst_mean_error"], np.hypot(2/np.pi,.25))
        self.assertAlmostEqual(full["local_worst_mean_error"], 1.)
        self.assertAlmostEqual(full["worst_clock_difference"], 0.)
        self.assertAlmostEqual(result["mean_strain"]*1e6, 52.5)
        self.assertAlmostEqual(result["pose"]["mean_m"][1]*1e6, .2625)

    def test_partial_affine(self):
        data = dict(case(order=1), window_s=[.1,.6], frequencies_Hz=[.3,1.4])
        for row in strain(**data, clock_pairs_s=[[0,-.2],[1,1.5]])["sampling"]:
            self.assertLess(row["worst_clock_difference"], 1e-14)
        self.assertEqual(len(strain(**data)["sampling"]), 2)
        with self.assertRaises(ValueError):
            strain(**dict(data, frequencies_Hz=[-1]))
