import unittest

import numpy as np

from benchmarks.shoe_partner_positivity import inspect, witness
from benchmarks.shoe_partner_cosine import study


class Positive(unittest.TestCase):
    def test_negative_partial_from_positive_step(self):
        # First two moments of 2 on the left half, 0 on the right.
        c = [1., 2*np.sqrt(2)/np.pi]
        self.assertLess(c[0]-np.sqrt(2)*c[1], 0.)
        self.assertFalse(witness(c)["excludes_nonnegative"])
        self.assertFalse(witness([0.])["excludes_nonnegative"])

    def test_mask_quadrature(self):
        c = [1., 1.5, .1, -.2]
        r = witness(c)
        self.assertTrue(r["excludes_nonnegative"])
        x = (np.arange(64)+.5)/64
        v = np.array(r["mask"], float)
        phase = np.pi*np.outer(x, np.arange(len(v)))
        mask = abs(np.exp(1j*phase) @ v)**2
        y = c[0]+np.sqrt(2.)*np.cos(phase[:, 1:]) @ c[1:]
        mean = y @ mask/mask.sum()
        self.assertAlmostEqual(mean, r["mask_average_K"], delta=1e-14)
        self.assertGreater(r["retained_rms_floor_K"], 0.)
        self.assertLessEqual(r["negative_mean_floor_K"], np.maximum(0., -y).mean())

    def test_near_degenerate_exact_sign(self):
        # The minimum is 1 - c1/sqrt(2). Distinguish adjacent inputs.
        self.assertTrue(witness([1., np.sqrt(2.)])["excludes_nonnegative"])
        self.assertFalse(witness([1., np.nextafter(np.sqrt(2.), 0.)])["excludes_nonnegative"])
        for bad in ([], [np.inf], [[0.]]):
            with self.assertRaises(ValueError):
                witness(bad)

    def test_return(self):
        r = inspect(study(count=17, bins=32))
        self.assertEqual([d["modes"] for d in r["shoe"]], [1, 2, 4, 8, 16, 17])
        self.assertTrue(r["sheet"][-1]["excludes_nonnegative"])
