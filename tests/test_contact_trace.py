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
