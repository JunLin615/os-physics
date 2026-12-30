import unittest

import numpy as np

from benchmarks.shoe_strip_graded import compare
from os_physics.contact_heat import lumped_substeps


class LumpedSubsteps(unittest.TestCase):
    def test_exact_constant(self):
        c, h, g = np.array([1., 3.]), np.array([2., 8.]), np.array([1., 6.])
        r = lumped_substeps(c, h, g, 1., .5)
        self.assertEqual(r["substeps"], 3)
        self.assertEqual(r["limiting_node"], 1)
        for count, ok in ((3, True), (2, False)):
            diagonal = c-(.5*h+.5*g)/count
            self.assertEqual(np.all(diagonal >= 0), ok)
        free = lumped_substeps(c, h, g*0., 1., 1.)
        self.assertIsNone(free["limiting_node"])
        self.assertEqual(free["substeps"], 1)
        with self.assertRaises(ValueError):
            lumped_substeps(c, h, -g, 1., 1.)

    def test_plan(self):
        r = compare(True, bins=2, depths=(16,), refinement=2, fractions=[0., .1, 1.],
                    lump_bath=True, theta=.5, axial=True, heat_substeps="auto")["cases"][0]
        self.assertGreater(r["sign_plan"]["substeps"], 1)
        self.assertEqual(r["failed_sign_steps"], 0)
        self.assertGreaterEqual(r["min_K"], 0.)
        with self.assertRaises(ValueError):
            compare(False, heat_substeps="auto")
