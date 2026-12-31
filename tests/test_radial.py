import unittest

import numpy as np

from os_physics import examples, import_contact
from os_physics._mount_events import _radial_crossings
from os_physics._radial import Guide


class Radial(unittest.TestCase):
    def test_rigid_and_tangent(self):
        x = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0],
                      [0, 0, 2], [1, 0, 2], [0, 1, 2]], float)
        def bearing(ids):
            return ids, np.ones(3)/3, x[ids].mean(axis=0)
        g = Guide(x, bearing([0,1,2]), bearing([3,4,5]), clearance_m=.001, stiffness_N_m=1000)
        u = np.cross([.001, -.002, .003], x)+[.01, 0, 0]
        np.testing.assert_allclose(g.G @ u.ravel(), 0., atol=1e-17)
        u[3:] += [.003, .004, 0]
        u = u.ravel()
        np.testing.assert_allclose(g.force(u), [2.4, 3.2, 0])
        self.assertAlmostEqual(g.report(u)["energy_J"], .008)
        forces = (g.G.T @ g.force(u)).reshape(-1,3)
        np.testing.assert_allclose(np.cross(x, forces).sum(axis=0), 0, atol=1e-14)
        v = np.sin(np.arange(18))
        diff = (g.force(u+1e-8*v)-g.force(u-1e-8*v))/2e-8
        np.testing.assert_allclose(g.tangent(u) @ v, g.G.T @ diff, atol=1e-6)

    def test_reverse(self):
        d = np.array([4., 0, 0])
        roots = list(_radial_crossings(-d/2, d/2, d, d, 1.))
        np.testing.assert_allclose(roots, [(.25, False), (.75, True)])

    def test_mount(self):
        job = examples.load("analysis/mount_supports")
        job["ties"][0]["radial"] = dict(clearance_m=4e-7, stiffness_N_m=1e6)
        job["vibration"]["transient"]["event_step_s"] = 1e-7
        data = import_contact.solve(**job)
        v = data["vibration"]
        self.assertEqual(v["transient"][0]["radial"][0]["margin_m"],
                         data["result"]["history"][v["stage"]]["structure"]["ties"][0]["radial"]["margin_m"])
        self.assertEqual([e["transition"] for e in v["events"] if e["kind"] == "radial"],
                         ["engage", "clear", "engage"])
        for event in v["reintegration"]["transitions"]:
            if event["kind"] == "radial":
                a, b = event["bracket_s"]
                self.assertLessEqual(b-a, 1e-7)
        self.assertTrue(any(s["radial"][0]["energy_J"] > 0 for s in v["transient"]))
        self.assertLess(max(s["max_free_residual_N"] for s in v["transient"]), 1e-8)
