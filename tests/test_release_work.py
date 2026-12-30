import unittest

import numpy as np

from benchmarks.release_work import compare, pulse
from os_physics.contact_history import unload


class Work(unittest.TestCase):
    def test_local_release(self):
        angles = np.arange(32)*np.pi/16
        cap = 5e5*(1+np.cos(angles))
        initial = dict(shear_Pa=np.column_stack((cap, cap*0)), slip_m=np.zeros_like(cap),
                       dissipated_J_m2=np.zeros_like(cap))
        for travel in (0., .5e-6, 2e-6):
            point = unload(initial, 1e12, cap, [[-travel, 0.]]*len(cap))
            loss = pulse(5e5, 1e12, travel)["loss_J_m2"]
            reconstructed = np.cos(np.outer(angles, np.arange(3))) @ loss
            np.testing.assert_allclose(point["dissipated_J_m2"], reconstructed,
                                       rtol=1e-14, atol=1e-15)

    def test_storage_and_registration(self):
        fixed, shifted = [compare(.5e-6, gap, 16, .8) for gap in (0., .0005)]
        for row in (fixed, shifted):
            self.assertAlmostEqual(row["residual_J_m2"], 0., delta=1e-12)
            self.assertAlmostEqual(sum(row["storage_J_m2"]), .25, delta=1e-12)
            self.assertGreater(row["second_harmonic_K"][1], 9e-5)
        self.assertLess(*fixed["origin_K"])
        self.assertGreater(*shifted["origin_K"])

    def test_zero_conversion(self):
        self.assertEqual(compare(.5e-6, 0., 4, 0.)["origin_K"], [0., 0.])
        with self.assertRaises(ValueError):
            pulse(1., 1., -1.)
