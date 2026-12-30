import unittest

import numpy as np

from os_physics.contact_replay import remesh


class Replay(unittest.TestCase):
    x = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
    a = [[0, 1, 2], [0, 2, 3]]
    b = [[0, 1, 3], [3, 1, 2]]
    pair = ["shoe", "shoe"]
    p = np.ones(4)
    t = np.tile([2., 0.], (4, 1))

    def run_step(self, history, p, t, pair=pair, y=x):
        return remesh(self.x, self.a, self.pair, history, y, self.b, pair, p, t, 1., 1.)

    def test_diagonal_and_moment(self):
        # One old vertex has nonzero trial shear. Its P1 integral
        # changes if the field is simply sampled at the new vertices.
        t = self.t.copy()
        t[1:] = 0.
        r = self.run_step([(0*self.p, -t)], 3*self.p, 0*t)
        self.assertAlmostEqual(r["force_N"][0], 2/3)
        self.assertAlmostEqual(r["stored_J"], 1/3)
        np.testing.assert_allclose(self.x.T @ r["nodal_N"], [[.25, 0.], [.25, 0.]])

    def test_open_and_persist(self):
        p = self.x[:, 0]-.5
        r = self.run_step([(self.p, self.t)], p, self.t)
        self.assertAlmostEqual(r["opened_m2"], .5)
        self.assertAlmostEqual(r["closed_m2"], .5)
        self.assertAlmostEqual(r["opening_loss_J"], .25)
        self.assertAlmostEqual(r["stored_J"], 1/48)
        self.assertAlmostEqual(r["loss_J"]+r["stored_J"], .25)
        self.assertAlmostEqual(r["force_N"][0], .125)

    def test_reentry_after_partial_opening(self):
        # Positive half retains at most x-.5, open half loses its memory.
        r = self.run_step([(self.p, self.t), (self.x[:, 0]-.5, self.t)], self.p, self.t)
        self.assertAlmostEqual(r["force_N"][0], .125)
        self.assertAlmostEqual(r["loss_J"], 0.)
        self.assertAlmostEqual(r["stored_J"], 1/48)

    def test_uncovered_and_changed(self):
        for args in (dict(pair=["shoe", "other"]), dict(y=self.x+.2)):
            r = self.run_step([(self.p, self.t)], self.p, self.t, **args)
            self.assertIn("unresolved", r)
            self.assertNotIn("force_N", r)
        with self.assertRaises(ValueError):
            self.run_step([], self.p, self.t)
