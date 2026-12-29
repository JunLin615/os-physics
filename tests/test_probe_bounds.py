import unittest

import numpy as np

from benchmarks.auxiliary_probe import readings
from benchmarks.probe_drift import reference, stages, study
from os_physics.probe_bounds import probe_bounds


class ProbeBounds(unittest.TestCase):
    def test_fixed_matches_network_and_splitting(self):
        law = stages(.2, 0.)
        for stage in law:
            stage.update(contact_W_K=[.2]*2, lead_W_K=[.01]*2, link_W_K=[.12]*2)
        result = probe_bounds([.4]*2, [3.]*2, law)
        expected = readings(.4, .2, .01, auxiliary=3., coast=10.)
        for side in range(2):
            np.testing.assert_allclose(result[[0, 2], side, 1:], expected, atol=2e-11, rtol=0)

    def test_drift_within_box(self):
        for d in (0., .15, .3):
            y = reference(d)
            result = probe_bounds([.396, .404], [2.9, 3.1], stages(.2, d))
            self.assertTrue(np.all(result[:, 0] <= y))
            self.assertTrue(np.all(y <= result[:, 1]))

    def test_heating_only(self):
        stage = dict(duration_s=10., power_W=2.6, contact_W_K=[0., 0.],
                     lead_W_K=[0., 0.], link_W_K=[0., 0.])
        result = probe_bounds([.1, .4], [2., 3.], [stage])
        np.testing.assert_equal(result[0], [[313., 300., 300.]]*2)
        stage["link_W_K"] = [2., 1.]
        with self.assertRaises(ValueError):
            probe_bounds([.1, .4], [2., 3.], [stage])

    def test_refinement_and_drift(self):
        coarse = study(.3, runs=128)
        fine = study(.3, runs=128, n=2)
        fixed = study(0., runs=128, n=2)
        self.assertLess(fine["retained"][1], coarse["retained"][1])
        self.assertLess(fixed["retained"][1], fine["retained"][1])
