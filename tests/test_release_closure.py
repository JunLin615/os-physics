import math
import unittest

import numpy as np

from benchmarks.release_closure import compare
from benchmarks.release_rejoin import history


class Closure(unittest.TestCase):
    def test_constant_h_oblique_phase(self):
        a = (9., 1e6, .0001, 3e-5, "insulated")
        b = (1., 1e6, .0001, 1e-5, "insulated")
        reference = np.zeros((2, 2))
        for m, loss in enumerate([.3125, .375, .0625]):
            steps = [(.001, 0., -.0005, 0., (1600*loss, 0.)),
                     (.001, 0., .25, 0., None),
                     (.001, 0., 0., 0., (0., 0.))]
            for j, row in enumerate(history(a, b, m*math.tau/.001, 8, steps)[1:]):
                reference[j] += row["surface_K"].real
        errors = []
        for n in (32, 64):
            r = compare(steps=n, gap_travel_m=.00025, background=25000., slope=0.)
            actual = np.array([r["joined_origin_K"], r["origin_K"]])
            errors.append(abs(actual-reference).max())
        self.assertLess(errors[1], .26*errors[0])
        self.assertLess(errors[1], 2e-7)

    def test_full_closure_mean_from_storage(self):
        r = compare(approach_m=0.)
        self.assertEqual(r["sampled_closed_fraction"], 1.)
        a, b = r["storage_J_m2"]
        self.assertAlmostEqual(r["pressure_mean_Pa"], 1e6*(a+2*b), delta=1e-7)

    def test_partial_and_open(self):
        r = compare()
        cold = compare(alpha_K=(0., 0.))
        self.assertEqual(cold["pressure_mean_Pa"], 0.)
        self.assertTrue(0 < r["sampled_closed_fraction"] < 1)
        self.assertGreater(abs(r["storage_J_m2"][0]-cold["storage_J_m2"][0]), 1e-5)
        self.assertLess(max(abs(np.array(r["gap_defect_J_m2"]))), 1e-13)
        self.assertLess(max(r["max_step_defect_J_m2"]), 1e-14)
        self.assertLess(abs(r["residual_J_m2"]), 1e-13)

    def test_unresolved(self):
        with self.assertRaisesRegex(RuntimeError, "unresolved"):
            compare(max_iterations=1)
        with self.assertRaises(ValueError):
            compare(samples=16)
