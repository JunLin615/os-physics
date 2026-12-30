import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._stop_acceleration import _roof, envelopes


class Acceleration(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).parents[1]/"examples/stop_motion.json"
        self.case = json.loads(path.read_text())

    def test_exact_threshold(self):
        # At 8/3 µm/s² brake to rest after 3/8 s, remain at zero
        # penetration and accelerate away symmetrically. The original
        # parabola with nonzero impulse is allowed as well.
        for a in (2., 2.6, 8/3, 4.):
            data = solve(dict(self.case, acceleration_m_s2=[[a*1.e-6]*6]))
            lo, hi = data["impulse_N_s"]
            self.assertLess(lo, 25/24)
            self.assertGreater(hi, 25/24)
            if a < 8/3:
                self.assertGreater(lo, 0.)
            else:
                self.assertEqual(lo, 0.)

    def test_impossible_knots(self):
        with self.assertRaisesRegex(ValueError, "velocity bands"):
            solve(dict(self.case, acceleration_m_s2=[[1.e-6]*6]))
        with self.assertRaisesRegex(ValueError, "position bands"):
            solve(dict(self.case, penetration_m=[[0.]*6, [1.e-6]*6], acceleration_m_s2=[[2.e-6]*6]))
        for changes in (dict(acceleration_m_s2=[[-1.]*6]), dict(acceleration_m_s2=[[0.]*5]),
                        dict(acceleration_m_s2=[[0.]*6], fourth_derivative_m_s4=[[0.]*6])):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **changes))

    def test_constant_velocity(self):
        out = solve(dict(self.case, penetration_m=[[0.]*6, [1.]*6], acceleration_m_s2=[[0.]*6],
                         velocity_m_s=[[1.]*6]*2, area_m2=1., stiffness_N_m3=1.))
        lo, hi = out["impulse_N_s"]
        self.assertLess(lo, .5)
        self.assertGreater(hi, .5)
        np.testing.assert_allclose(out["stored_change_J"], .5)

    def test_integrated_velocity_extrema(self):
        # Peak of the triangular velocity is 1 at x=1/2, and the two
        # primitive extrema are at x=1/4 and 3/4.
        total, panel = _roof(np.array([-1.]), np.array([-1.]), np.array([4.]), 2.)
        np.testing.assert_allclose(total, 0.)
        np.testing.assert_allclose(panel(0., 1.), [[1.], [-.25], [.25]])

    def test_perturbed_knots(self):
        # Independent smooth trajectories for each node.
        t = np.array([0., 2.])[:, None]
        phase = np.arange(6)
        p = np.sin(t+phase)
        v = np.cos(t+phase)
        dp, dv = np.full_like(p, .01), np.full_like(v, .03)
        bound = envelopes(2., p+dp, v-dv, dp, dv, np.ones(6), np.eye(6)[[0,1,2,3,4,5,0,1,2]], .02)
        for i in range(10):
            x, y, _ = bound(i/10, (i+1)/10)
            for limits, ref in ((x, np.sin), (y, np.cos)):
                values = ref(np.linspace(i/5, (i+1)/5, 20)[:, None]+phase)
                lo, hi = limits.reshape(2, -1)[:, :6]
                self.assertTrue((lo <= values).all())
                self.assertTrue((hi >= values).all())
