import unittest

import numpy as np

from benchmarks.base_probe_gain import study, intersect
from benchmarks.base_probes import request
from os_physics.project import run


class CommonGain(unittest.TestCase):
    def test_signed_intersections(self):
        self.assertEqual(intersect([.9, 1.1], 0., .5, .5), [.9, 1.1])
        self.assertIsNone(intersect([.9, 1.1], 0., .51, .5))
        self.assertEqual(intersect([.5, 1.5], -2., -2., .5), [.75, 1.25])

    def test_direct_boundary(self):
        rows = study([.005], [.002, .003], [.95, 1.05], [.5e-6, 3e-6])["rows"]
        self.assertEqual(rows[1]["status"], "unresolved")
        self.assertIn("coverage", rows[1]["reason"])
        result = rows[0]["candidates"][0]
        self.assertEqual(result["first_gain"], [.95, 1.05])
        self.assertEqual(result["joint_gain"][0], .95)

        def direct(gain):
            data = request()
            probe = data["relative_probes"]["side"]
            probe["readout"] = dict(tau_s=.005, initial_m=0.)
            probe["log"]["clock_offset_s"] = .002
            for channel in data["acceleration_logs"].values():
                channel["m_s2_per_unit"] *= gain
            out = run(data, "base_history")["relative_probes"]["side"]
            return out["candidates"][0]["predicted_minus_log_m"]

        edge = result["joint_gain"][1]
        self.assertAlmostEqual(direct(edge)[1], -3e-6, delta=1e-16)
        self.assertLess(direct(edge+1e-5)[1], -3e-6)
        np.testing.assert_allclose(sorted(direct(g)[1] for g in result["first_gain"]),
                                   result["held_out_residual_m"], atol=1e-16, rtol=0.)
