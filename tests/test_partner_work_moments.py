import unittest

import numpy as np

from benchmarks.shoe_partner_face import piece_range
from os_physics.contact_trace import _weighted_envelope, trace


class WorkMoments(unittest.TestCase):
    def test_early_late_and_saturated_rate(self):
        # Shape [1-t,t,0]. The lower bound is attained by a constant
        # slip rate, the upper by a constant rate after delayed yield.
        bary = np.array([[1., -1., 0.], [0., 1., 0.], [0., 0., 0.]])
        for a, b in ((0., 2.), (3., 0.), (1., 1.), (2., 5.)):
            for start in (0., .25, .75):
                x, w = np.polynomial.legendre.leggauss(2)
                t = start+(1-start)*(1+x)/2
                q = w*(a+(b-a)*t)*(1-start)/2
                r = _weighted_envelope(bary, 0., 1., a, b, 1., 1., 1., q.sum())
                self.assertAlmostEqual(r["time"][0], (a+2*b)/(3*(a+b)))
                self.assertAlmostEqual(r["time"][1], (q @ t)/q.sum())
                self.assertAlmostEqual(r["centre"][1]+r["radius"][1], (q @ t)/q.sum())

    def test_projected_work_on_stretching_face(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        plate = np.column_stack([np.zeros(3), yz])
        x = np.array([plate, plate*[1., 2., 1.]])
        args = yz, [[0, 1, 2]], x, [[1., .3, .2]]*2, [.35, .2], 1., 10., .2
        r = trace(*args, reentry="reset", last_bins=8, projected=True, allocation_pieces=True,
                  work_moments=True)
        for p in r["allocation_pieces"]:
            a, b = p["fraction"]
            exact = .3*np.log((1+b)/(1+a))/(b-a)
            self.assertLessEqual(abs(p["mean"]["centre"][1]-exact), p["mean"]["radius"][1]+1e-14)
            self.assertLess(p["mean"]["radius"][1], p["radius"][1])
        with self.assertRaises(ValueError):
            trace(*args, reentry="reset", last_bins=8, projected=True, work_moments=True)

    def test_crossing_a_refined_edge_keeps_full_range(self):
        # Averages of physical coordinates alone cannot resolve a crease.
        data = dict(nodes=[0, 1, 3], centre=[.5, .3, .2], radius=[.1, .1, 0.],
                    mean=dict(centre=[.5, .3, .2], radius=[0., 0., 0.]))
        vertex = np.zeros((1, 1, 9))
        vertex[0, 0, 1] = 1.
        pieces = [(0, 1., data)]
        raw = piece_range(pieces, 2, vertex)
        self.assertGreater(raw[0, 1], raw[0, 0])
        np.testing.assert_array_equal(raw, piece_range(pieces, 2, vertex, weighted=True))

    def test_unavailable_moment_and_unchanged_allocation(self):
        no_lower = np.outer([.2, .3, .5], [.26, -1., 1.])
        self.assertIsNone(_weighted_envelope(no_lower, 0., 1., 1., 1., 1., 1., 1., .5))
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        x = np.column_stack([np.zeros(3), yz])
        args = yz, [[0, 1, 2]], [x, x+[0., .1, 0.]], [[1., .3, .2]]*2, [.3, .2], 1., 10., .2
        opts = dict(reentry="reset", last_bins=2, projected=True, allocation_pieces=True)
        old = trace(*args, **opts)
        r = trace(*args, work_moments=True, **opts)
        for p in r["allocation_pieces"]:
            self.assertIn("time", p.pop("mean"))
        self.assertEqual(old, r)

    def test_delayed_yield_excludes_elastic_interval(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        x = np.column_stack([np.zeros(3), yz])
        # Constant unit pressure, cap .25, and stiffness 8. Sliding
        # starts after .03125 m, halfway through the first chord.
        r = trace(yz, [[0, 1, 2]], [x, x+[0., .125, 0.]], [[1., .5, .25]]*2,
                  [.5, .25], 1., 8., .25, reentry="reset", last_bins=1,
                  projected=True, allocation_pieces=True, work_moments=True)
        a, b = r["allocation_pieces"]
        np.testing.assert_allclose(a["mean"]["time"], [.75, .75])
        np.testing.assert_allclose(b["mean"]["time"], [.5, .5])
        self.assertAlmostEqual(a["mean"]["centre"][1], .5-.75*.0625)
        self.assertLess(max(a["mean"]["radius"]), 1e-14)

    def test_cap_chord_removes_mass_switch_from_representative(self):
        bary = np.array([[1., -1., 0.], [0., 1., 0.], [0., 0., 0.]])
        for work in [1., np.nextafter(1., 2.)]:
            r = _weighted_envelope(bary, 0., 1., .5, 1.5, 1., 1., 1., work)
            self.assertEqual(r["over_capacity"], work > 1.)
            self.assertAlmostEqual(r["time"][1], 1. if work > 1. else 7/12)
            self.assertAlmostEqual(r["cap_chord"][1], 7/12)

    def test_multiplicity_bias_and_cap_representative(self):
        from benchmarks.shoe_partner_face import vertices
        from benchmarks.shoe_partner_rebalance import assign

        c = [.625, .25, .125]
        p = dict(nodes=[0, 1, 3], centre=c, radius=[.125]*3,
                 mean=dict(centre=c, radius=[.125]*3, cap_chord=c))
        points = vertices(p, 2)
        np.testing.assert_allclose(points.mean(axis=0), [.775, .225])
        np.testing.assert_allclose(np.unique(points, axis=0).mean(axis=0), [.75, .25])
        parts = [(0, 1., p)]
        q = assign(parts, 2, 1, cap_chord=True)
        np.testing.assert_array_equal(q, [[.25, .5, 0., 0., .25, 0., 0., 0., 0.]])
        self.assertGreater(abs(q-assign(parts, 2, 1)).max(), .01)
        p["mean"] = None
        np.testing.assert_array_equal(q, assign(parts, 2, 1, cap_chord=True))

    def test_latest_two_rate_split_by_independent_quadrature(self):
        from os_physics.contact_trace import _latest

        q, w = np.polynomial.legendre.leggauss(2)
        for u, v in ((0., 1.), (1., 0.), (.4, 1.), (1., 1.)):
            t = _latest(u, v, 1., 9.)
            x = np.r_[t*(1+q)/2, t+(1-t)*(1+q)/2]
            work = np.r_[t*w, 9*(1-t)*w]*(u*(1-x)+v*x)
            self.assertAlmostEqual(work @ x/work.sum(), t)
            if u == v:
                self.assertAlmostEqual(t, .75)
        self.assertEqual(_latest(1., 1., 0., 9.), 1.)

    def test_rotating_traction_centroid(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        x = np.column_stack([np.zeros(3), yz])
        r = trace(yz, [[0, 1, 2]], [x, x+[0., .2, 0.]], [[1., .5, .25]]*2,
                  [.5, .35], 1., 10., 1., reentry="reset", last_bins=1,
                  projected=True, allocation_pieces=True, work_moments=True)
        # Unit cap. Initial normal to the slipping disk points along
        # z. On the second chord the y component is tanh(1+t).
        q, w = np.polynomial.legendre.leggauss(16)
        t = (q+1)/2
        work = w*np.tanh(1+t)
        exact = work @ t/work.sum()
        old = r["allocation_pieces"][1]["mean"]
        lo, hi = old["flow_bound"]["time"]
        self.assertLess(lo, exact)
        self.assertLess(exact, hi)
        self.assertLess(hi, old["time"][1])

    def test_flow_bound_survives_excess_when_direction_is_fixed(self):
        bary = np.array([[1., -1., 0.], [0., 1., 0.], [0., 0., 0.]])
        r = _weighted_envelope(bary, 0., 1., 1., 1., 1., 1., 1., np.nextafter(1., 2.), (1., 1.))
        self.assertTrue(r["over_capacity"])
        self.assertEqual(r["time"], [.5, 1.])
        self.assertEqual(r["flow_bound"]["time"], [.5, .5])

    def test_delayed_release_with_constant_flow(self):
        from os_physics.contact_trace import _direction_floor

        # The trial 2t first meets the shrinking cap 2(1-t) at .5.
        # Work is proportional to 1-t on the remaining interval.
        t, r = _direction_floor(2., 0., np.zeros(2), np.array([2., 0.]), 0.)
        self.assertEqual((t, r), (.5, 1.))
        bary = np.array([[1., -1., 0.], [0., 1., 0.], [0., 0., 0.]])
        mean = _weighted_envelope(bary, 0., 1., 2., 0., 1., 4., 1., 1., (0., 4.), (t, r))
        np.testing.assert_allclose(mean["direction_bound"]["time"], [2/3, 2/3])
        self.assertAlmostEqual(mean["direction_bound"]["centre"][1], 2/3)

    def test_angle_floor_and_reversal(self):
        from os_physics.contact_trace import _direction_floor

        # Initial cosine .6 and constant cap. Reversing the initial
        # shear on release reaches yield on the opposite side at t=2/3.
        onset, floor = _direction_floor(1., 1., np.array([.6, .8]), np.array([1., 0.]), 0.)
        self.assertEqual(onset, 0.)
        self.assertAlmostEqual(floor, .6)
        t, floor = _direction_floor(1., 0., np.array([-1., 0.]), np.array([2., 0.]), 0.)
        self.assertAlmostEqual(t, 2/3)
        self.assertAlmostEqual(floor, 1.)

    def test_release_centroid_within_original_piece(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        x = np.column_stack([np.zeros(3), yz])
        r = trace(yz, [[0, 1, 2]], [x, x+[0., .1, 0.]], [[2., .5, .25], [0., .5, .25]],
                  [.5, .25], 1., 10., 1., reentry="reset", last_bins=1,
                  projected=True, allocation_pieces=True, work_moments=True)
        p, = r["allocation_pieces"]
        # t=2/3 onset, then work proportional to 1-t up to t=1.
        # Global centroid 7/9 gives 5/9 within the final half.
        mean = p["mean"]["direction_bound"]
        np.testing.assert_allclose(mean["time"], [5/9, 5/9])
        self.assertAlmostEqual(mean["centre"][1], .5-.1*7/9)
