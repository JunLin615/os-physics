import unittest

import numpy as np

from benchmarks.feedback_solid_box_transfer import square_kernel, transfer
from benchmarks.feedback_solid_parity import full_kernel


class BoxTransfer(unittest.TestCase):
    def test_all_four_parities(self):
        for m in (1, 2, 4):
            np.testing.assert_allclose(square_kernel(m, 32), full_kernel(m, 32), atol=1e-12)

    def test_hot_candidate_and_failed_start(self):
        source = dict(watts=3.995, candidates=[dict(temperature_K=[325.32208]*4),
                                               dict(temperature_K=[299.]*4),
                                               dict(temperature_K=[325.32208]*4)])
        result = transfer(source, 4, 256)
        self.assertIn("unresolved", result["trials"][1])
        self.assertEqual(result["trials"][0]["candidate"], result["trials"][2]["candidate"])
        state, = result["candidates"]
        self.assertAlmostEqual(state["mean_K"], 324.591069, places=5)
        self.assertLess(state["inversion_K"], 1e-7)
