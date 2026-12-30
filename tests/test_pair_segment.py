from fractions import Fraction as Q
import json
from pathlib import Path
import unittest

from os_physics import solve
from os_physics.pulse_pair import asymmetric_pair


def model():
    return json.loads((Path(__file__).parents[1]/"examples/pulse_pair.json").read_text())


class PairSegment(unittest.TestCase):
    def test_both(self):
        case = model()
        s = case["segments"][0]
        for flag in (False, True):
            case["pair_reference"]["shared"] = flag
            actual = solve(case)["pair_reference"]
            inputs = {k: v for k, v in s.items() if k != "conductance_W_K"}
            expected = asymmetric_pair([.002, .004], [Q(.006)-Q(.002)]*2, .002,
                                       **inputs, shared=flag)
            self.assertEqual(actual, expected)
        del case["pair_reference"]
        self.assertNotIn("pair_reference", solve(case))

    def test_reject(self):
        for spec in (False, {}, {"shared": 1}, {"shared": True, "rate": 1}):
            with self.assertRaises(ValueError):
                solve(dict(model(), pair_reference=spec))
        case = model()
        case["segments"][0]["conductance_W_K"][0][1] = -.0020000000000000005
        with self.assertRaisesRegex(ValueError, "exactly symmetric"):
            solve(case)
        with self.assertRaisesRegex(ValueError, "diagonal"):
            solve(dict(model(), capacity_J_K=[[.002, .0001], [.0001, .004]]))
        with self.assertRaisesRegex(ValueError, "cold"):
            solve(dict(model(), initial_rise_K=[1, 0]))
