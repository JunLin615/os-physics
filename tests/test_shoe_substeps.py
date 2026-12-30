import unittest

import numpy as np

from benchmarks.friction_release import path
from benchmarks.shoe_withdraw import compare
from os_physics import solve
from os_physics.surface_contact import _substeps


class ReturnSteps(unittest.TestCase):
    def test_tangent(self):
        normal = np.array([[2., 1., -2.]])/3
        tangent = np.array([[1., -2., 0.]])/np.sqrt(5.)
        anchor = .4*tangent
        start = -normal
        end = -.6*normal+np.cross(normal, tangent)
        params = np.array([[2.], [1.], [.2], [0.], [0.]])

        def evaluate(x):
            law, _, _ = _substeps(start, x, anchor, normal, params, np.ones(1), 7)
            p, s, jac = law[:3]
            return (p[:, None]*normal+s)[0], jac[0]

        _, jac = evaluate(end)
        for axis in np.eye(3):
            d = 1e-6*axis
            diff = (evaluate(end+d)[0]-evaluate(end-d)[0])/(2e-6)
            np.testing.assert_allclose(diff, -jac @ axis, atol=1e-9, rtol=1e-8)

    def test_held_release(self):
        for m in (1, 4, 8):
            data = path("release", 1)
            data["slip_substeps"] = m
            end = solve(data)["history"][-1]
            self.assertAlmostEqual(end["input_J"], 4.5e-6*(1-1/m), delta=1e-16)
            self.assertEqual(end["resultants"][0]["closed_m2"], 0.)

    def test_coupled_replay(self):
        r = compare(3, 1, 0, preload=2, substeps=(1, 4), returns=4)
        single, refined = r["replay"]
        self.assertAlmostEqual(refined["loss_J"], r["coupled_loss_J"], delta=1e-17)
        self.assertGreater(refined["loss_J"], single["loss_J"])

    def test_scope(self):
        for options in (dict(slip_substeps=True), dict(slip_substeps=0),
                        dict(slip_substeps=2, slip_rule="release"), dict(slip_substeps=2, rail={}),
                        dict(slip_substeps=2, checkpoint={})):
            with self.assertRaisesRegex(ValueError, "slip_substeps"):
                solve(dict(path("release", 1), **options))
