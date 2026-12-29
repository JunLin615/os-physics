import unittest

import numpy as np

from benchmarks.pulse_planes import T, average, modal, pulse, read
from os_physics.base_response import sparse_history


class PulsePlanes(unittest.TestCase):
    def test_modal_integral(self):
        model = pulse(32)
        reference, trace = modal(model)
        self.assertAlmostEqual(reference["reading_rad"], -24.4151e-9, delta=1e-12)
        coarse, _ = modal(pulse(4))
        self.assertAlmostEqual(reference["reading_rad"], coarse["reading_rad"], delta=1e-15)
        errors = [read(model, average(trace[::stride]))["reading_rad"]-reference["reading_rad"]
                  for stride in (2,1)]
        self.assertAlmostEqual(errors[0]/errors[1], 4., delta=.1)

    def test_synchronous_translation(self):
        model = pulse(8)
        result = sparse_history(**model)
        t = np.asarray(result["times_s"])[16:]
        trace = np.asarray(result["relative_m"])[16:]
        # Unit triangular acceleration gives velocity T and displacement T² at 2T.
        absolute = trace.copy()
        absolute[:,:,2] += (T*(t-T))[:,None]
        relative = read(model, average(trace))
        moved = read(model, average(absolute))
        for key in ("common_rad","local_rad","residual_rad","reading_rad"):
            self.assertAlmostEqual(moved[key], relative[key], delta=1e-14)
        self.assertAlmostEqual(moved["near"]["total_m"] - relative["near"]["total_m"],
                               1.125*T*T, delta=1e-16)
