import unittest

import numpy as np

from benchmarks.fixture_pressure import impulse
from benchmarks.fixture_transfer import SIZE


class Impulse(unittest.TestCase):
    x, y = np.meshgrid(np.linspace(0, 1, 3), np.linspace(0, 1, 5), indexing="ij")
    unit = np.ones_like(x)
    scale = 1.e3*SIZE[0]*SIZE[1]/10

    def test_open_endpoints_and_compressed_interior(self):
        # 1 - 16*(s-.5)^2 > 0 between .25 and .75. Area under the arch is 1/3.
        for dt in (.1, 2.):
            row = impulse(-3*self.unit, -3*self.unit, 16/dt*self.unit, dt, 2)
            for key in ("lower_Ns", "upper_Ns"):
                self.assertAlmostEqual(row[key], dt*self.scale/3)
        row = impulse(self.unit, self.unit, -4*self.unit, 1., 0)
        self.assertAlmostEqual(row["lower_Ns"], self.scale/3)

    def test_sweeping_front(self):
        for x in (self.x, self.y):
            lo, hi = 0., np.inf
            for n in range(5):
                row = impulse(x, x-1., -self.unit, 1., n)
                self.assertGreaterEqual(row["lower_Ns"], lo)
                self.assertLessEqual(row["upper_Ns"], hi)
                lo, hi = row["lower_Ns"], row["upper_Ns"]
                self.assertLess(lo, self.scale/6)
                self.assertGreater(hi, self.scale/6)
            self.assertLess(hi-lo, .002*self.scale)
        with self.assertRaises(ValueError):
            impulse(self.x, self.y, self.unit, 0., 2)

    def test_dynamic_trace(self):
        from benchmarks.fixture_live import study, transient
        source = study("P1", trilinear=True, depth=0, include_temperature=True)
        dt = 3.e-6
        run = transient(source, 2, 2*dt, density=2700., impulse_depth=4)
        total = run["impulse"]
        first, second = (row["impulse"] for row in run["history"][1:])
        self.assertEqual(total["lower_Ns"], first["lower_Ns"]+second["lower_Ns"])
        self.assertGreater(total["lower_Ns"], 0.)
        self.assertGreater(total["upper_Ns"], total["lower_Ns"])
        with self.assertRaises(ValueError):
            transient(source, 1, impulse_depth=2)
