import unittest
from fractions import Fraction as Q

import numpy as np

from benchmarks.layer_scales import sensitivity
from benchmarks.layer_work_bounds import trials


class CornerScales(unittest.TestCase):
    def test_single_trace_and_area(self):
        _, _, _, fields, _ = trials(6, 4, True, corner=True, spans=(1, 2), single=True)
        trace = fields[0, 0, :, :, 1]
        self.assertEqual(trace[0, 0], 1)
        self.assertEqual(trace[1, 2], 1/16)
        self.assertFalse(trace[2:].any())
        self.assertFalse(trace[:, 4:].any())
        weights = np.array([1, 4, 2, 4, 2, 4, 2, 4, 1])/2400
        self.assertAlmostEqual(weights @ trace @ weights, .0025*.005/9)

    def test_temperature_norm(self):
        report = dict(single=True, heated=True, trial_lift_N_m="1", effective_area_m2="1")
        rate = sensitivity(report)
        square = Q(21, 540000)+Q(42, 380000)
        self.assertGreaterEqual(Q(rate)**2, square)
        self.assertAlmostEqual(rate**2, float(square))
        report["single"] = False
        with self.assertRaises(ValueError):
            sensitivity(report)

    def test_spans(self):
        with self.assertRaises(ValueError):
            trials(6, 4, True, corner=True, spans=(1, 3))
