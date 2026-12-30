from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.shoe_chart_error import barycentrics, difference, inside, rebuild
from benchmarks.shoe_lag_interval import sweep
from benchmarks.shoe_partner_common_heat import stripes
from os_physics.contact_partner import _partition


def row(bary):
    return dict(nodes=[0, 1, 3], bary=bary, fraction=[0., 1.], source_bin=0,
                piece=0, shoe_yz_m=[0., 0.], rate=[(0, 1, 1, 1)], shoe_J=1, platen_J=0)


class ChartError(unittest.TestCase):
    def test_half_ulp_lost_at_point(self):
        vertices = [[[1, 0], [2, 0], [2, 1]]]*2
        x = Q(1)+Q(1, 2**53)
        rounded = row(barycentrics(vertices, [[float(x), 0]]*2))
        exact = row(barycentrics(vertices, [[x, 0]]*2))
        delta = .01*2**-53
        self.assertEqual(difference(rounded, exact, [0, 1]), [[delta, delta], [0, 0]])
        self.assertEqual(sweep([rounded], [exact], 0, 0, [0, 0])["maximum_J"], [0, 0])
        self.assertEqual(sweep([rounded], [exact], delta, 0, [0, 0])["maximum_J"], [1, 1])

    def test_moving_triangle(self):
        # Axes grow independently. Exact position from the two intercepts.
        vertices = [[[0, 0], [1, 0], [0, 2]], [[0, 0], [2, 0], [0, 1]]]
        points = [[.5, .25], [.5, .25]]
        data = barycentrics(vertices, points)
        chart = dict(row(data), nodes=[0, 1, 2])
        origin = dict(chart, bary=[[1, 0, 0], [0]*3, [0]*3])
        enclosure = difference(origin, chart, [.25, .75])
        for t in (Q(1, 4), Q(1, 3), Q(3, 4)):
            for (lo, hi), expected in zip(enclosure, (Q(.01)*Q(.5)/(1+t), Q(.01)*Q(.25)/(2-t))):
                self.assertLessEqual(lo, expected)
                self.assertGreaterEqual(hi, expected)
        self.assertTrue(inside(data, [0, 1]))
        self.assertFalse(inside([[Q(1, 8), Q(-1), Q(1)]], [0, 1]))
        with self.assertRaises(ValueError):
            difference(chart, dict(chart, bary=[[0]*3]*3), [0, 1])

    def test_distinct_stages(self):
        yz = np.array([[0., 0.], [.01, 0.], [0., .01], [.01, .01]])
        plate = np.column_stack((np.zeros(4), yz))
        shoe = plate.copy()
        shoe[:, 0] -= .0001
        shoe[:, 1] += .0002
        frame = dict(yz_m=yz.tolist(), local_faces=[[0, 1, 3], [0, 3, 2]],
                     partner=dict(shoe_xyz_m=shoe.tolist(), platen_xyz_m=plate.tolist()))
        face, weights, _ = next(stripes(frame, 2, (1e-5, 2e-5, 3e-5)))
        q = weights @ np.array([shoe, shoe])[:, face]
        _, info = _partition([plate, plate], frame["local_faces"], q, 1.)
        saved = dict(row(info[0][0]), shoe_yz_m=(weights @ yz[face]).tolist())
        paths, ledger = rebuild([saved], [frame, frame])
        self.assertTrue(ledger[0]["inside_exact_face"])
        for key in ("determinant_yz_m", "interpolation_yz_m", "total_yz_m"):
            self.assertTrue(any(lo > 0 or hi < 0 for lo, hi in ledger[0][key]))
        for axis in (0, 1):
            actual = sum(Q(w)*Q(v) for w, v in zip(weights, shoe[face, axis+1]))
            polys = paths[0]["bary"]
            projected = sum(Q(yz[i, axis])*poly[0] for i, poly in zip(face, polys))
            self.assertEqual(projected, actual*sum(poly[0] for poly in polys))
