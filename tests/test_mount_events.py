import unittest

import numpy as np

from os_physics import examples
from os_physics._mount_events import _crossings


class MountEvents(unittest.TestCase):
    def test_hidden_pair(self):
        # (t-1/4)(t-3/4)
        crossings = list(_crossings(.1875, .1875, -1., 1.))
        np.testing.assert_allclose(crossings, [[.25, False], [.75, True]])
        self.assertFalse(list(_crossings(.25, .25, -1., 1.)))
        self.assertEqual(list(_crossings(1., 0., -1., -1.)), [(1., False)])

    def test_pulse(self):
        result = examples.solve("analysis/mount_modes")["vibration"]
        events = result["events"]
        self.assertEqual(events[0]["transition"], "open")
        self.assertEqual(events[0]["interval"], 5)
        ties = [e for e in events if e["kind"] == "tie"]
        self.assertEqual([e["transition"] for e in ties], ["slack", "taut"])
        for event in ties:
            i = event["interval"]
            left, right = result["transient"][i:i+2]
            dt = right["time_s"]-left["time_s"]
            z = (event["time_s"]-left["time_s"])/dt
            delta = np.zeros((16, 3))
            for row, q, sign in ((left, z, 1), (right, 1-z, -1)):
                delta += (1-q)**2*((1+2*q)*np.asarray(row["relative_m"])
                                   + sign*q*dt*np.asarray(row["relative_velocity_m_s"]))
            change = (delta[8::2, 0]-delta[:8:2, 0]) @ [2, 1, 1, 2]/6
            self.assertLess(abs(change+result["tie_extension_m"][0]), 1e-16)
