import unittest

import numpy as np

from benchmarks.fin_jitter_witness import candidate, compare
from benchmarks.fin_quantum import case


class JitterWitness(unittest.TestCase):
    def setUp(self):
        t = np.arange(26)/5
        self.data = case((t, np.minimum(t,1.)-np.maximum(0.,t-3.), np.zeros_like(t)),24,25)

    def test_direct(self):
        for near,far,sign in [(.81,1.19,1),(1.2,.8,-1)]:
            w = candidate(self.data,near,far,.002,sign)
            lo,hi = w["range_K"]
            self.assertLessEqual(lo-1e-11,w["quadrature_K"])
            self.assertGreaterEqual(hi+1e-11,w["quadrature_K"])
            self.assertLess(w["quadrature_estimate_K"],1e-10)
            self.assertLess(max(map(abs,w["rounding_K"])),.005)
            self.assertLessEqual(max(map(abs,w["shift_s"])),.002)

    def test_constant(self):
        self.data["near_K"] = [300]*26
        result = compare(self.data,.001)
        self.assertEqual(result["initial_margin_K"],0)
        self.assertFalse(result["bracketed"])
        # Opposing independent digit errors alone cannot give a
        # strict initial margin on a constant nominal input.
        self.assertGreater(result["reversal_margin_K"],0)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            compare(self.data,.1)
        self.data["far_bins"][0][2] = .5
        with self.assertRaises(ValueError):
            candidate(self.data,.8,1.2,.001,1)
