import unittest

import numpy as np

from benchmarks.shoe_solid import case
from os_physics import surface_contact
from os_physics.contact_heat import operator
from os_physics.overlap import TRIANGLE_RULE


class ClippedContactHeat(unittest.TestCase):
    def test_all_traces(self):
        for patch, trace in (({}, np.eye(3)), (dict(interior_level=0), TRIANGLE_RULE),
                             (dict(nonmatching=True), TRIANGLE_RULE)):
            for p in ([1., -4., -5.], [-2., 1., 3.], [2., 0., 5.], [-1., -1., -1.]):
                params = np.zeros((7, 3))
                params[5] = .25
                params[6] = 2.
                C, blocks = surface_contact._front_exchange(
                    [patch], np.zeros(3, int), np.ones(3)/6, trace @ p, params)
                ref = operator(np.eye(3)*[0., 1., 1.], [[0, 1, 2]], p, 2., .25)
                np.testing.assert_allclose(trace.T @ C @ trace, ref.toarray(), atol=1.e-15)
                np.testing.assert_array_equal(C.toarray(), blocks[0])

    def test_coupled_tilt(self):
        data = case(2, 0, 4)
        data["steps"] = data["steps"][:7]
        data["thermal"]["times_s"] = data["thermal"]["times_s"][:8]
        for s in data["steps"]:
            s["rotation_rad"] = [[0., 0., -5e-5]]
        old = surface_contact.solve(**data)["history"]
        new = surface_contact.solve(**data, clip_heat=True)["history"]
        for i, h in enumerate(new):
            u = np.array(h["structure"]["displacement_m"])
            x = np.array(data["structure"]["nodes_m"])
            patch = data["patches"][0]
            shift = data["steps"][i]["support_m"][0][0]
            p = patch["kn_Pa_m"]*(u[:, 0]-shift-5e-5*x[:, 1]-patch["gap_m"])
            B = operator(x, patch["faces"], p, patch["slope_W_KN"])
            np.testing.assert_allclose(h["exchange_nodal_W"], B @ (np.array(h["temperature_K"])-290.),
                                       rtol=1e-11, atol=1e-12)
            self.assertAlmostEqual(sum(h["conductance_W_K"]), B.sum(), delta=1e-13)
            self.assertLess(abs(h["imbalance_J"]), 1e-12)
            self.assertEqual(len(h["exchange_blocks_W_K"]), len(patch["faces"]))
        self.assertGreater(abs(sum(old[5]["conductance_W_K"])-sum(new[5]["conductance_W_K"])), .007)
        self.assertGreater(np.max(abs(np.array(old[5]["temperature_K"])-new[5]["temperature_K"])), 1e-4)
        self.assertGreater(np.max(abs(np.array(old[5]["pressure_Pa"])-new[5]["pressure_Pa"])), 1.)
        self.assertEqual(sum(new[-1]["conductance_W_K"]), 0.)

    def test_scope(self):
        for options in (dict(thermal=None), dict(rail={}), dict(clip_heat=1)):
            with self.assertRaisesRegex(ValueError, "clip_heat"):
                surface_contact.solve(**(dict(case(), clip_heat=True) | options))
