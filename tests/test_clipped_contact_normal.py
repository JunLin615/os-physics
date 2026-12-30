import unittest

import numpy as np

from benchmarks.shoe_solid import case
from os_physics import surface_contact
from os_physics.contact_heat import operator
from os_physics.overlap import TRIANGLE_RULE


class ClippedNormal(unittest.TestCase):
    def test_hidden_contact_and_tangent(self):
        # Only a corner is pressed. All three interior samples are open.
        p = TRIANGLE_RULE @ [1., -4., -5.]
        self.assertTrue(np.all(p < 0))

        def mass(s):
            return surface_contact._front_normal([dict(interior_level=0)], np.zeros(3, int),
                                                 np.ones(3)/6, s)

        self.assertAlmostEqual((mass(p) @ p).sum(), 1/180)
        for d in np.eye(3)*1e-5:
            plus, minus = p+d, p-d
            change = mass(plus) @ plus - mass(minus) @ minus
            np.testing.assert_allclose(change, 2*(mass(p) @ d), rtol=1.e-8, atol=1.e-16)

    def test_coupled_work(self):
        data = case(2, 0, 4)
        data["steps"] = data["steps"][:7]
        data["thermal"]["times_s"] = data["thermal"]["times_s"][:8]
        for s in data["steps"]:
            s["rotation_rad"] = [[0., 0., -5e-5]]
        result = surface_contact.solve(**data, clip_heat=True, clip_normal=True, slip_substeps=4)
        x = np.array(data["structure"]["nodes_m"])
        patch = data["patches"][0]
        for step, h in zip(data["steps"], result["history"]):
            ux = np.array(h["structure"]["displacement_m"])[:, 0]
            travel = ux-step["support_m"][0][0]-5e-5*x[:, 1]-patch["gap_m"]
            B = operator(x, patch["faces"], patch["kn_Pa_m"]*travel, 1.)
            self.assertAlmostEqual(sum(h["normal_weights_N"]), B.sum(), delta=1e-11)
            self.assertAlmostEqual(h["normal_elastic_J"], .5*(B @ travel).sum(), delta=1e-17)
            r = h["resultants"][0]
            np.testing.assert_allclose(r["normal_error_N"], 0., atol=1e-11)
            np.testing.assert_allclose(r["normal_moment_error_Nm"], 0., atol=1e-12)

    def test_scope(self):
        for options in (dict(clip_normal=1), dict(rail={}), dict(slip_rule="chord")):
            with self.assertRaisesRegex(ValueError, "clip_normal"):
                surface_contact.solve(**(dict(case(), clip_normal=True) | options))
