import json
import unittest

import numpy as np

from os_physics import solid_pulse
from os_physics._pulse_area import _project, TRIANGLE_RULE
from test_pulse_area import area_case


def swept(axis, force):
    job = area_case(axis, force)
    job["stops"]["search"] = "swept"
    return job


class SweptPulse(unittest.TestCase):
    def test_half_span(self):
        # Unit traction only on x+y <= 1/2. Check force and first moments
        # independently of the projection code.
        tri = np.eye(3)[:,1:]
        n = np.array([0.,0.,1.])
        q = _project(tri, n, [(.5*tri, n, np.tile([1.,0.,0.],(3,1)))])
        self.assertAlmostEqual(q[:,0].sum()/6,1/8)
        np.testing.assert_allclose((TRIANGLE_RULE @ tri).T @ q[:,0]/6,[1/48]*2)
        # Transport from the xy plane to the yz plane.
        q = _project(tri,np.array([1.,0.,0.]),[(tri,n,np.tile([1.,0.,0.],(3,1)))])
        np.testing.assert_allclose(q,np.tile([0.,0.,-1.],(3,1)))

    def test_work_and_restart(self):
        job = swept(0,-10.)
        row = solid_pulse.solve(**job)
        s = row["steps"][0]
        self.assertGreater(s["stops"]["midpoint_iterations"],1)
        self.assertAlmostEqual(s["stops"]["interval_geometry"]["projected_m2"],
                               .5*(1.+s["relative_m"][1][0]/2))
        self.assertLess(abs(s["mechanical_residual_J"]),1e-13)
        self.assertGreater(s["slip_J"],0.)
        tail = solid_pulse.solve(**job,restart=json.loads(json.dumps(row["restart"])))
        job["segments"] *= 2
        self.assertEqual(tail["steps"],solid_pulse.solve(**job)["steps"][1:])

    def test_whole_crossing(self):
        # Kinematic stress test only. A triangle travels across an entire
        # seat between saves. Neither endpoint sees any common area.
        job = swept(0,0.)
        job["structure"]["fixed"] = [i for i in range(24) if i>=9 or i%3]
        job["preload"]["displacement_m"] = [[-1.2,0.,0.]]*4+[[0.]*3]*4
        job["initial"] = dict(velocity_m_s=[[60.,0.,0.]]*3+[[0.]*3]*5)
        job["structure"]["materials"][0]["E_Pa"] = 1.
        row = solid_pulse.solve(**job)["steps"][0]
        self.assertEqual(row["stops"]["transient_pairs"],[[0,0,0]])
        self.assertGreater(row["slip_J"],0.)
        segment = job.pop("segments")[0]
        event = solid_pulse.to_event(**job,segment=segment,tolerance_s=1e-6)
        a,b = event["bracket_s"]
        self.assertLess(a,.2/60)
        self.assertGreater(b,.2/60)
        self.assertLess(b-a,1e-6)

    def test_open(self):
        job = swept(2,45.)
        segment = job.pop("segments")[0]
        event = solid_pulse.to_event(**job,segment=segment,tolerance_s=1e-6)
        self.assertTrue(event["remaining"])
        self.assertIn("open",event["result"]["steps"][0]["stops"]["state"])
