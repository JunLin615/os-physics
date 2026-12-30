import unittest

import numpy as np

from benchmarks.stop_gradient import impulse_range, partition, study
from benchmarks.stop_footprint import studies


class ImpulseRange(unittest.TestCase):
    def test_pair(self):
        # k=2, compliance=0.5, constant force on the second spring.
        data = np.array([[-2., 6., -2.], [1., 1., 1.]])/16
        k = np.full(2, 2.)
        expected = 1/16+1/(12*np.sqrt(2))
        previous = impulse_range(data, k, 1.)[1]
        for tol in (.125, .01, 1e-5):
            result = partition(data, np.eye(2)*.5, k, 1., tol)
            a, b = result["unresolved_impulse_range_N_s"]
            missing = expected-result["covered_impulse_N_s"]
            self.assertLessEqual(a, missing)
            self.assertGreaterEqual(b, missing)
            self.assertLess(b-a, previous)
            previous = b-a

    def test_against_continuation(self):
        expected = list(studies(1, 1))[-1]["impulse_N_s"]
        lo, hi = study(1, 1, 4.57875e-7, 1.e-4)["impulse_range_N_s"]
        self.assertLess(lo, expected)
        self.assertGreater(hi, expected)
