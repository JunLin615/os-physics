from fractions import Fraction
from itertools import product
import unittest

from benchmarks.base_interactions import contrast, study


def design():
    rows = []
    for x, y, z in product((0, 1), repeat=3):
        a = 4+x+2*y+3*z+4*x*y-5*x*z+6*y*z-7*x*y*z
        sensor = dict(requested_m=[0., .1, 0., .1], active_m=[0., .1, 0., .1], coverage=1.)
        row = dict(cells=[2+2*x, 2+y, 3+z], vertices_s=[[0., 1.]],
                   sensors=dict(first=sensor, second=sensor))
        for key, sign in (("maximum", 1), ("minimum", -1)):
            row[key] = dict(time_adjusted_rad=[sign*a]*2,
                            independent_time_adjusted_rad=[2*sign*a]*2)
        rows.append(row)
    return rows


class MeshEffects(unittest.TestCase):
    def test_mixed(self):
        data = study(reversed(design()))
        self.assertEqual(data["cells_by_axis"], [[2, 4], [2, 3], [3, 4]])
        values = dict(x=1, y=2, z=3, xy=4, xz=-5, yz=6, xyz=-7,
                      joint_change=4, joint_minus_additive=-2)
        for name, expected in values.items():
            self.assertEqual(data["effects_rad"]["maximum"][name], [expected]*2)
            self.assertEqual(data["effects_rad"]["independent_minimum"][name], [-2*expected]*2)

    def test_outward(self):
        a, b = contrast({"A": [.3, .4], "B": [.1, .2]}, {"A": 1, "B": -1})
        self.assertLessEqual(a, Fraction(.3)-Fraction(.2))
        self.assertGreaterEqual(b, Fraction(.4)-Fraction(.1))

    def test_incomparable(self):
        for rows in ([], design()[:-1], design()+design()[:1]):
            with self.assertRaises(ValueError):
                study(rows)
        rows = design()
        rows[-1]["sensors"]["second"]["coverage"] = .5
        with self.assertRaises(ValueError):
            study(rows)
        rows = design()
        del rows[-1]["maximum"]["time_adjusted_rad"]
        with self.assertRaises(ValueError):
            study(rows)
