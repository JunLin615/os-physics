import unittest

import numpy as np

from benchmarks.shoe_strip_pulse import compare, pulse


class Pulse(unittest.TestCase):
    def test_unloading(self):
        # Initial cap 1 Pa falls linearly to zero halfway through.
        # No motion. The energy remaining after a quarter is 1/4.
        rows = [dict(yz_m=[[0., 0.], [2., 0.], [0., 1.]], local_faces=[[0, 1, 2]],
                     signed_Pa=[p]*3, trial_Pa=[[1., 0.]]*3,
                     mu=1., ramp=True, restarted=False) for p in (1., -1.)]
        heat, events, reference = pulse(rows, 4, 0)
        np.testing.assert_allclose(reference, [.5e-12/3]*3)
        np.testing.assert_allclose(heat.sum(axis=1), [.375e-12, .125e-12, 0., 0.])
        np.testing.assert_allclose(events[:, 0], [0., .125e-12, 0., 0.])
        np.testing.assert_allclose(events[:, 2], [.375e-12, 0., 0., 0.])
        with self.assertRaises(ValueError):
            pulse(rows, 0, 0)

    def test_frozen_path(self):
        r = compare(4)
        self.assertLess(r["split_defect_J"], 1e-19)
        self.assertLess(r["peak_defect_J"], 1e-19)
        self.assertLess(r["bath_J"][0], r["bath_J"][1])
        self.assertTrue(r["pair_exceeded"])
        single = compare(1)
        self.assertEqual(single["bath_J"][0], single["bath_J"][1])
        self.assertAlmostEqual(single["step_J"], r["step_J"], delta=1e-19)
