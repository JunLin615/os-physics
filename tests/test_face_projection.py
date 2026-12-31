import unittest

import numpy as np

from os_physics import examples
from os_physics._remap import restore
from os_physics.overlap import TRIANGLE_RULE


class Projection(unittest.TestCase):
    def setUp(self):
        corners = np.array([[0,0,0], [1,0,0], [1,1,0], [0,1,0]])
        def samples(faces):
            return (TRIANGLE_RULE @ corners[faces]).reshape(-1, 3)
        old = samples([[0,1,2], [0,2,3]])
        self.new = samples([[0,1,3], [1,2,3]])
        self.normals = np.tile([0.,0.,1.], (6,1))
        self.state = dict(frame="base", sample_m=old, patch_index=[0]*6, normal=self.normals,
                          anchor_m=old, cumulative_J=[3], weight_m2=[1/6]*6,
                          pressure_Pa=2+6*old[:,0], shear_Pa=old[:,1:2]*[1,0,0],
                          projection_mu=[.5])

    def solve(self):
        return restore(self.state, "base", self.new, np.zeros(6, int), self.normals,
                       np.full(6, 1/6))

    def test_crossing_diagonals(self):
        anchors, work, report = self.solve()
        np.testing.assert_allclose(anchors, self.new)
        self.assertEqual(work.tolist(), [3])
        np.testing.assert_allclose(report["pressure_Pa"], 2+6*self.new[:,0])
        np.testing.assert_allclose(report["shear_Pa"], self.new[:,1:2]*[1,0,0])
        pair = report["pairs"][0]
        np.testing.assert_allclose(pair["after_N"], [.5,0,5])
        np.testing.assert_allclose(pair["after_Nm"], [2.5,-3,-1/3])

    def test_disconnected(self):
        self.new[:,0] += .1
        with self.assertRaisesRegex(ValueError, "coverage"):
            self.solve()

    def test_full_assembly(self):
        r = examples.solve("analysis/remesh_contact")
        old, new = [r["fields"][k]["result"] for k in ("reference", "rebuilt")]
        self.assertEqual(len(r["transfer"]["hot"]["initial_K"]), 9)
        self.assertNotEqual(len(old["sample_m"]), len(new["sample_m"]))
        for body in r["transfer"].values():
            self.assertAlmostEqual(body["difference_J"], 0., places=11)
        end = old["history"][-1]
        self.assertEqual(r["transferred_case"]["ties"][0]["core_initial_K"],
                         end["tie_cores"][0]["core_K"])
        pairs = new["contact_transfer"]["pairs"]
        self.assertEqual(len(pairs), 3)
        for p, prev, first in zip(pairs, end["resultants"], new["history"][0]["resultants"]):
            np.testing.assert_allclose(p["after_N"], prev["force_N"], atol=1e-12)
            np.testing.assert_allclose(p["after_Nm"], prev["moment_Nm"], atol=1e-14)
            self.assertAlmostEqual(first["cumulative_slip_work_J"]-first["slip_work_J"],
                                   prev["cumulative_slip_work_J"], places=17)
        self.assertGreater(pairs[1]["tension_Pa"], 0)
        self.assertGreater(pairs[1]["shear_excess_Pa"], 0)
        self.assertGreaterEqual(min(new["history"][0]["pressure_Pa"]), 0)
