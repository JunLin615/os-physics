import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.tank_windows import study, witness


class MeterResets(unittest.TestCase):
    def test_signed_offsets(self):
        signal = [1., 1., -1., 0.]
        # With no timing error or noise the zero must exactly cancel each plateau.
        for positions, jump in [([2], 2.), ([2, 3], 1.99)]:
            self.assertIsNone(witness(signal, 0., 1., 0., resets=positions, jump_W=jump))
        result = witness(signal, 0., 1., 0., resets=[2, 3], jump_W=2.)
        np.testing.assert_allclose(result["zeros_W"], [-1., 1., 0.])

    def test_single_pulse(self):
        # With no dead time all windows shift together. The last untouched
        # reading permits 0.08 W, the first permits that plus the jump,
        # capped at 0.1 W. A late shift can move power outside the record.
        for jump, threshold in [(0., .84), (.01, .83), (.05, .82)]:
            result = witness([1., 0., 0.], 1., .1, .08, 0., resets=[1], jump_W=jump)
            self.assertAlmostEqual(result["required_s"], threshold)
            np.testing.assert_allclose(result["shifts_s"], threshold)

    def test_independent_meters(self):
        record = dict(total_delta_W=[0., 1., 0.], wall_delta_W=[-1., -1., 0.],
                      export_delta_J=-.5)
        with patch("benchmarks.tank_windows.scenarios", return_value=([], [], [record])):
            for cuts, expected in [([1], 0), ([2], 1)]:
                result = study(0., 1., 0., 0., total_resets=[1, 2], wall_resets=cuts)
                self.assertFalse(result["unresolved"])
                self.assertEqual(len(result["missed"]), expected)
            self.assertEqual(result["missed"][0]["wall"]["resets"], [2])

    def test_invalid(self):
        for positions in [[0], [1, 1], [2, 1], [3], [False], [1.5]]:
            with self.assertRaises(ValueError):
                witness([0.]*3, 1., 0., 0., resets=positions)
        for limit in [-1., np.nan, np.inf]:
            with self.assertRaises(ValueError):
                witness([0.]*3, 1., 0., 0., resets=[1], jump_W=limit)
