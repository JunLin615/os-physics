import unittest

from benchmarks.guide_distributed import candidate, verify
from benchmarks.guide_relaxation import system


class Distributed(unittest.TestCase):
    def setUp(self):
        _, self.data = system(2, 1, 1, 3, 0)
        self.row = dict(axial=3, n=2)

    def test_unfinished(self):
        trial = candidate(self.data, [0]*16, 8, passes=1)
        self.assertFalse(trial["stable"])
        result = verify(self.row, self.data, trial, 1)
        self.assertGreater(result["bound"]["radius_N"], 0)
        self.assertNotIn("energy_gap_upper_J", result)

    def test_stable(self):
        trial = candidate(self.data, [0]*16, 8)
        self.assertTrue(trial["stable"])
        result = verify(self.row, self.data, trial, 1)
        self.assertGreater(result["bound"]["radius_N"], trial["history"][-1]["sampled_residual_N"])
        self.assertEqual(result["faces"][1]["fixed_N"], [0, 0])

    def test_zero(self):
        _, data = system(2, 0, 0, 3, 0)
        trial = candidate(data, [0]*16, 4)
        result = verify(self.row, data, trial, 1)
        self.assertEqual(result["bound"]["radius_N"], 0)
        self.assertEqual(result["faces"][1]["distributed_N"], [0, 0])
