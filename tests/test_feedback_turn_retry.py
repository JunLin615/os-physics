import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from benchmarks.feedback_spot_turn import turn


class Retry(unittest.TestCase):
    def test_stall_preserved(self):
        seed = [306., 309., 309., 1.6]
        stalled = SimpleNamespace(success=False, status=5, message="stalled",
                                  x=np.array(seed), fun=np.zeros(4))
        with patch("benchmarks.feedback_spot_turn.root") as solver:
            # The retry must pass the same residual check as the first fit.
            solver.side_effect = [stalled, SimpleNamespace(success=True, message="bad",
                                                           x=np.array(seed), fun=np.ones(4))]
            with self.assertRaisesRegex(RuntimeError, "stalled"):
                turn(2, seed, h=.001, curved=True)
            self.assertEqual(solver.call_count, 2)
            self.assertEqual(solver.call_args.args[1], seed)
            self.assertEqual(solver.call_args.kwargs["tol"], 1e-10)
        stalled.fun = np.ones(4)
        with patch("benchmarks.feedback_spot_turn.root", return_value=stalled) as solver:
            with self.assertRaisesRegex(RuntimeError, "unresolved"):
                turn(2, seed, h=.001, curved=True)
            self.assertEqual(solver.call_count, 1)
