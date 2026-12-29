import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.fixture_diagonals import study


class Diagonals(unittest.TestCase):
    def test_fixed_input(self):
        rows = study(plane=1, layers=1, depth=1)["rows"]
        self.assertEqual([(r["interpolation"], r["reverse_z"]) for r in rows],
                         [("P1", False), ("P1", True), ("Q1", False), ("Q1", True)])
        for row in rows:
            self.assertGreater(row["path"]["std_stress_Pa"][2][2], 0.)
        # For a common random rounding threshold U, each coordinate's
        # conditional mean is 1/2 + (1/2-U)/n. Reflect z for 1-z.
        for row, sign in zip(rows[:2], (-1, 1)):
            mean = .05-.05*(1/8+(.05+sign*(.1+.5))/24)
            self.assertAlmostEqual(row["mean_delta_K"], mean)
        for row in rows[2:]:
            self.assertAlmostEqual(row["mean_delta_K"], .05-.05/8)
        spread = [abs(rows[i]["tilt_nrad"]-rows[i+1]["tilt_nrad"]) for i in (0, 2)]
        self.assertLess(spread[1], spread[0])

    def test_failed_motion(self):
        with patch("benchmarks.fixture_diagonals._mechanical",
                   side_effect=ArithmeticError("unresolved")) as solve:
            rows = study(plane=1, layers=1)["rows"]
        self.assertEqual(len(rows), 4)
        self.assertTrue(all(row["unresolved"] == "unresolved" for row in rows))
        # Bottom corner x=y=1 has delta=-0.05. Top vertices are all at 0.1 K.
        for call in solve.call_args_list:
            np.testing.assert_allclose(call.args[1][32:], [-.05]+[.1]*33)
