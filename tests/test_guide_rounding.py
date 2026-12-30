import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.guide_rounding import STAGES, trace
from os_physics import solve


class Rounding(unittest.TestCase):
    def test_replay(self):
        case = json.loads((Path(__file__).parents[1]/"examples/stop_guide_path.json").read_text())
        case.update(degree=3, panels=2, pixels=4)
        reference, _ = trace(case)
        expected = solve(case)
        self.assertEqual(json.loads(str(reference["result"])), expected)
        _, check = trace(case, STAGES, reference)
        self.assertTrue(check["same_result"])
        self.assertEqual(sum(check["changed"].values()), 0)
        # Replace a force just before time integration.
        reference["snapshot_1_1"][0] += .1
        _, check = trace(case, STAGES, reference)
        self.assertFalse(check["same_result"])
        self.assertEqual(check["changed"]["snapshot"], 1)
        # beta = -1/3 then -1, so the two mean weights are 5/9 and 1/3.
        np.testing.assert_allclose(check["impulse_delta_N_s"], [.1*.2*8/9]*2)
        self.assertEqual(solve(case), expected)
