import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.replay_gap_coupled import refine
from benchmarks.replay_gap_force import force_range


class GapForce(unittest.TestCase):
    def test_shared_wedge_cancels_in_force_but_changes_contact(self):
        eye = csr_matrix(np.eye(2))
        report = refine(eye, np.array([2., 2.]), eye, np.ones(2), 1., 3, check=True,
                        profiles=[[-1, 1]])
        check = report["check"]
        self.assertTrue(check["strict_signs"])
        # Compression =(1-a+b)/2 + (1-a-b)/2. First switch at a=b=0.5.
        lo, hi = force_range(check, .25)["compression_N"]
        self.assertLessEqual(lo, .75)
        self.assertGreaterEqual(hi, 1.25)
        self.assertAlmostEqual(hi-lo, .5)
        self.assertIn("unresolved", force_range(check, .5))

    def test_invalid_and_unresolved(self):
        for value in (-1., float("nan")):
            with self.assertRaises(ValueError):
                force_range({}, value)
        self.assertIn("unresolved", force_range({"strict_signs": False}, .1))
