import unittest

import numpy as np

from benchmarks.shoe_strip_offset import compare
from os_physics.contact_front import shift_interval


class Offset(unittest.TestCase):
    def test_bounds(self):
        a = np.array([[[1., 3.], [0., 0.]], [[5., 4.], [0., 0.]]])
        r = shift_interval(a, 5., [2., 0.])
        np.testing.assert_allclose(r["interval_m"], [2., 5.])
        self.assertEqual(r["lower"]["step"], 1)
        np.testing.assert_allclose(shift_interval(a, 5., [-1., 0.])["interval_m"], [-5., -2.])
        self.assertEqual(shift_interval([[[1., 1.]]], 1., [1., 0.])["interval_m"], [1., 1.])

    def test_impossible(self):
        r = shift_interval([[[0., 2.]]], 1., [1., 0.])
        self.assertIsNone(r["interval_m"])
        self.assertIn("transverse", r)
        r = shift_interval([[[0., 2.], [0., -2.]]], 1., [0., 1.])
        self.assertIsNone(r["interval_m"])
        self.assertGreater(r["lower"]["value_m"], r["upper"]["value_m"])
        with self.assertRaises(ValueError):
            shift_interval([[[0., 1.]]], 1., [0., 0.])

    def test_translated_path(self):
        old, new = [compare(x, level=0, bins=1) for x in (0., .16e-6)]
        self.assertTrue(old["frozen"]["exceeded"])
        self.assertFalse(new["frozen"]["exceeded"])
        self.assertEqual(old["frozen"]["limit_m"], new["frozen"]["limit_m"])
        self.assertLess(new["preparation_J"], old["preparation_J"])
