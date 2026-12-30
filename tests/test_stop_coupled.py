import unittest

import numpy as np

from benchmarks.stop_coupled import case
from os_physics import solve
from os_physics._pressure_windows import coupled_windows


class Coupled(unittest.TestCase):
    def test_events(self):
        # Two simultaneous changes, then one release.
        def state(t):
            return np.array([t-.3, (.3-t)*(.8-t)])
        pieces, events = coupled_windows([[0, 1]], 0., 1., state, 2, 1.e-7)
        self.assertEqual(len(pieces), 3)
        self.assertEqual([e["entering"] for e in events], [True, False, True])
        for event, root in zip(events, [.3, .3, .8]):
            a, b = event["bracket_s"]
            self.assertTrue(a <= root <= b and b-a <= 1.e-7)
        with self.assertRaisesRegex(ValueError, "resolution"):
            coupled_windows([[0, 1]], 1.e16, 1.e16+2, state, 2, 1.e-7)

    def test_oblique(self):
        data = case(tolerance_s=.0002)
        r = solve(data)["stop_crossings"]["readout"]
        step, = r["intervals"]
        enter, leave = [e for e in step["coupled_events"] if e["sample"] == 10]
        a, b = step["detached_sample_windows_s"][10][0]
        self.assertGreater(enter["bracket_s"][0]-a, .009)
        self.assertGreater(b-leave["bracket_s"][1], .009)
        self.assertAlmostEqual(r["coupled_gauss_N_s"], .32627381, places=6)
        self.assertLess(r["gauss_N_s"], .32625)
        data["stop_crossings"]["readout"]["coupled_panels"] = True
        with self.assertRaisesRegex(ValueError, "coupled_panels"):
            solve(data)
