from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import unittest

from benchmarks.fin_clock_witness import _reading, _validate


class ClockWitness(unittest.TestCase):
    def test_signed_drive_and_both_radii(self):
        x, z = 3.-4j, -2.+.5j
        d, b = [.5, -.25], 4.
        centre, error = _reading(x, .125, z, .25, d, b)
        self.assertEqual(centre, (2*complex(*d)*z*x).real+b)
        for u, v in product((1, -1, 1j, -1j), repeat=2):
            value = (2*complex(*d)*(z+.25*u)*(x+.125*v)).real+b
            self.assertLessEqual(abs(Q(value)-centre), error)
        # When all errors align the cross term is essential.
        centre, error = _reading(3., .25, 2., .5, [.5, 0.], 0.)
        self.assertGreaterEqual(centre+error, 3.25*2.5)

    def test_physical_controls(self):
        root = Path(__file__).parents[1]
        case = json.loads((root/"benchmarks/data/fin_clock_witness.json").read_text())
        rod = json.loads((root/"examples/fin_channels.json").read_text())["loaded_cover"]["rod"]
        changed = _validate(rod, case)
        self.assertEqual(changed["probes"], rod["probes"])
        for invalid in (dict(case, ppm="67.19"), dict(case, clock=[.14, 0., 0.]),
                        dict(case, coefficients=dict(case["coefficients"], length_m=.2))):
            with self.assertRaises(ValueError):
                _validate(rod, invalid)
