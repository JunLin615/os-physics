import unittest

import numpy as np

from benchmarks.stop_ramp import compare, slab


class Ramp(unittest.TestCase):
    def test_resolvent(self):
        # One Euler step solves T''=T/(alpha*dt), prescribed dt at each end.
        x = np.linspace(0., .02, 17)
        for dt in (.5, 5.):
            rise = slab(x, np.array([0., dt]), 512, True)[1]
            length = np.sqrt(1e-5*dt)
            expected = dt*np.cosh((x-.01)/length)/np.cosh(.01/length)
            np.testing.assert_allclose(rise, expected, atol=1e-10, rtol=0)

    def test_late_lag(self):
        x = np.array([0., .01, .02])
        np.testing.assert_allclose(slab(x, np.array([0., 200.]), 20)[1], [200., 195., 200.])

    def test_nodal_transfer(self):
        rows = compare(steps=4)["cases"]
        self.assertGreater(rows["fem"]["impulse_range_N_s"][0], .29)
        for name in ("continuous", "backward"):
            self.assertEqual(rows[name]["impulse_range_N_s"], [0., 0.])
        uniform = compare(axial=1, steps=1)["cases"]
        for row in uniform.values():
            np.testing.assert_allclose(row["impulse_range_N_s"], uniform["fem"]["impulse_range_N_s"])
