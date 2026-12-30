import json
from pathlib import Path
import unittest

from os_physics import solve


class Gates(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/force_gates.json").read_text())

    def test_overlap_and_clipping(self):
        # At shift 1/2-d the nominal contrast is 1-16 d²/3.
        # Clipping the low force loses 8 (1/16-d)²/3 of the error allowance.
        r = solve(self.case)
        self.assertEqual(r["envelope_shift_s"], [-23/48, 23/48])
        self.assertAlmostEqual(r["range_N"][1], 167/144)
        self.assertEqual(r["range_N"][0], -r["range_N"][1])

    def test_common_record(self):
        case = dict(self.case, gates=[[.5, 1.5, 1], [.5, 1, -.5], [1, 1.5, -.5]])
        self.assertEqual(solve(case)["range_N"], [0., 0.])
        case.update(gates=[[.5, 1.5, 1]], error_N=[0., 0.])
        self.assertEqual(solve(case)["range_N"], [2., 3.])

    def test_discontinuous_error(self):
        case = dict(self.case, force_N=[1]*3, error_N=[2, 0], shift_s=[0, 0])
        self.assertEqual(solve(dict(case, gates=[[0, 2, -1]]))["range_N"], [-2., -.5])

    def test_invalid(self):
        for change in (dict(times_s=[0, 1, 1]), dict(error_N=[1]), dict(gates=[[0, 0, 1]]),
                       dict(shift_s=[0, .51]), dict(force_N=[0, True, 1])):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **change))
