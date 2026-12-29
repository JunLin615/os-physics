import unittest

import numpy as np

from benchmarks.shoe_restart import coupon, restart, reference
from os_physics import solve


class Restart(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model, cls.node = coupon()

    def test_continuation(self):
        r = restart(self.model, self.node, 2)
        whole = solve(dict(self.model, times_s=[0., .5, 1.], snapshot_indices=[0, 1, 2]))
        np.testing.assert_allclose(r["temperature_K"], whole["temperature_K"], atol=1e-9, rtol=0)
        self.assertAlmostEqual(r["heat_J"], sum(i["stop_feedback"]["heat_J"]
                                                for i in whole["intervals"]), places=9)

    def test_local_refinement_misses_event(self):
        r = restart(self.model, self.node, 2, depth=3)
        ref = reference(self.model["structure"], gap_m=5.15e-6, watch=self.node)
        self.assertAlmostEqual(ref["switch_s"][0], .59747, places=5)
        self.assertGreater(r["brackets_s"][0][0], ref["switch_s"][0])
        self.assertEqual(len(r["rejected"]), 3)

    def test_unresolved(self):
        m = dict(self.model, stop_feedback=dict(self.model["stop_feedback"], max_iterations=1))
        r = restart(m, self.node, 1, depth=1)
        self.assertFalse(r["complete"])
        self.assertNotIn("heat_J", r)
        self.assertEqual([v["span_s"] for v in r["rejected"]], [[0, 1], [0, .5]])
