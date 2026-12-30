import unittest

import numpy as np

from os_physics.contact_trace import trace


class MaterialTrace(unittest.TestCase):
    def test_round_trip(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
        f = [[0, 1, 3], [0, 3, 2]]
        platen = np.column_stack([np.zeros(4), yz])
        x = np.array([platen, platen+[0., .2, 0.], platen])
        for name, back in (("reset", .08), ("carried", .06)):
            r = trace(yz, f, x, [[1., .1, .5]]*3, [.1, .5], 1., 10., .2, reentry=name)
            self.assertEqual([e["kind"] for e in r["edges"]], ["exit", "entry"])
            self.assertAlmostEqual(r["edges"][0]["storage_J_m2"], .002)
            np.testing.assert_allclose(r["slip_m"], [.08, back])
            np.testing.assert_allclose(r["loss_J_m2"], [.016, .2*back])
            np.testing.assert_allclose(r["shear_Pa"], [-.2, 0.], atol=1e-14)
            np.testing.assert_allclose(np.sum(r["platen_weights_J_m2"], axis=1), r["loss_J_m2"])
        end = trace(yz, f, x[:2], [[1., .1, .5]]*2, [.1, .5], 1., 10., .2, reentry="reset")
        self.assertIsNone(end["shear_Pa"])

    def test_delayed_reentry_work(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
        f = [[0, 1, 3], [0, 3, 2]]
        plate = np.column_stack([np.zeros(4), yz])
        x = np.array([plate, plate+[0., .2, 0.], plate])
        for name, first in (("reset", .006), ("carried", .002)):
            r = trace(yz, f, x, [[1., .1, .5]]*3, [.1, .5], 1., 10., .2,
                      reentry=name, last_bins=4)
            bins = np.asarray(r["last_platen_bins_J_m2"])
            np.testing.assert_allclose(bins.sum(axis=1), [0., 0., first, .01], atol=1e-15)
            np.testing.assert_allclose(bins.sum(axis=0), r["platen_weights_J_m2"][-1])

    def test_material_allocation(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
        f = [[0, 1, 3], [0, 3, 2]]
        plate = np.column_stack([np.zeros(4), yz])
        x = np.array([plate, plate+[0., .2, 0.], plate])
        # During reverse sliding reference y runs uniformly from
        # .04 to .1 on the platen, z=.5 and work=.012 J/m².
        exact = .012*np.array([.5, 0., .43, .07])
        previous = np.inf
        for n in (4, 16, 64):
            r = trace(yz, f, x, [[1., .1, .5]]*3, [.1, .5], 1., 10., .2,
                      reentry="carried", last_bins=n)
            centre = np.sum(r["moving_platen_bins_J_m2"], axis=0)
            radius = np.sum(r["moving_radius_J_m2"], axis=0)
            self.assertTrue((abs(centre-exact) <= radius+1e-16).all())
            self.assertAlmostEqual(centre.sum(), exact.sum())
            self.assertLess(radius.max(), previous)
            previous = radius.max()
        self.assertGreater(abs(r["platen_weights_J_m2"][-1][3]-centre[3]), radius[3])

    def test_rational_weights(self):
        from os_physics.contact_trace import _envelope
        # Fixed point y=.3,z=.2 on a triangle whose y axis stretches
        # from one metre to two. Exact second weight .3/(1+t).
        bary = np.array([[.5, .8, 0.], [.3, 0., 0.], [.2, .2, 0.]])
        q, r = _envelope(bary, .4, .6)
        self.assertAlmostEqual(q.sum(), 1.)
        self.assertAlmostEqual(q[1]-r[1], .3/1.6)
        self.assertAlmostEqual(q[1]+r[1], .3/1.4)
        self.assertLess(q[1]+r[1], .225)  # whole-chord midpoint
        # Area is (t-.5)^2+.01. Negative middle Bernstein coefficient
        # requires subdivision before using a convex hull.
        bary = np.outer([.2, .3, .5], [.26, -1., 1.])
        q, r = _envelope(bary, 0., 1.)
        np.testing.assert_allclose(q, [.2, .3, .5])
        self.assertLess(max(r), 1e-13)

    def test_stretching_face(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        plate = np.column_stack([np.zeros(3), yz])
        x = np.array([plate, plate*[1., 2., 1.]])
        args = yz, [[0, 1, 2]], x, [[1., .3, .2]]*2, [.35, .2], 1., 10., .2
        r = trace(*args, reentry="reset", last_bins=32, projected=True)
        # Initial preload already saturates the cap. The first chord
        # carries .02 J/m² over t=[0,.5] at uniform power. The second
        # carries .01 J/m². The projected weight is .3/(1+t).
        exact = .3*(.04*np.log(1.5)+.02*np.log(2./1.5))
        centre = np.sum(r["moving_platen_bins_J_m2"], axis=0)
        radius = np.sum(r["moving_radius_J_m2"], axis=0)
        self.assertAlmostEqual(centre.sum(), .03)
        self.assertLess(abs(centre[1]-exact), radius[1])
        self.assertGreater(abs(r["platen_weights_J_m2"][0][1]-exact), radius[1])
        with self.assertRaises(ValueError):
            trace(*args, reentry="reset", projected=True)

    def test_inside_step(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        x = np.array([np.column_stack([np.zeros(3), yz])]*2)
        q = [[.2, .75, .2], [.2, .15, .2]]
        for axis in (2, 0):
            plate = x.copy()
            plate[1, 1, axis] = 1.
            args = yz, [[0, 1, 2]], plate, q, q[0][1:], 1., 10., .2
            a = trace(*args, reentry="reset")
            b = trace(*args, reentry="carried")
            self.assertEqual(len(a["edges"]), 2 if axis == 2 else 0)
            if axis == 2:
                np.testing.assert_allclose(a["loss_J_m2"], np.asarray(a["slip_m"])*.04)
                self.assertGreater(b["loss_J_m2"][0], a["loss_J_m2"][0])
            else:
                self.assertEqual(a, b)
            fast = trace(*args, reentry="reset", work=False)
            self.assertEqual(fast["shear_Pa"], a["shear_Pa"])
            self.assertNotIn("loss_J_m2", fast)
        with self.assertRaises(ValueError):
            trace(*args, reentry="unknown")

    def test_piece_records(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        plate = np.column_stack([np.zeros(3), yz])
        args = yz, [[0, 1, 2]], [plate, plate*[1., 2., 1.]], [[1., .3, .2]]*2, [.35, .2], 1., 10., .2
        raw = trace(*args, reentry="reset", last_bins=5, projected=True)
        row = trace(*args, reentry="reset", last_bins=5, projected=True, allocation_pieces=True)
        pieces = row.pop("allocation_pieces")
        self.assertEqual(row, raw)
        centre = np.zeros((5, 3))
        radius = np.zeros_like(centre)
        for record in pieces:
            i = record["bin"]
            ids = record["nodes"]
            centre[i, ids] += record["work_J_m2"]*np.asarray(record["centre"])
            radius[i, ids] += record["work_J_m2"]*np.asarray(record["radius"])
            for t in np.linspace(*record["fraction"], 21):
                actual = .3/(1+t)
                self.assertLessEqual(abs(actual-record["centre"][1]), record["radius"][1]+1e-15)
        np.testing.assert_allclose(centre, raw["moving_platen_bins_J_m2"])
        np.testing.assert_allclose(radius, raw["moving_radius_J_m2"])
        with self.assertRaises(ValueError):
            trace(*args, reentry="reset", last_bins=3, allocation_pieces=True)
