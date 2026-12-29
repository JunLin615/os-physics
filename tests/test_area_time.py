import unittest

from os_physics.overlap import solve


class AreaTime(unittest.TestCase):
    def read(self, values, window=(0., 1.), x=0., times=(0., 1.)):
        a = dict(nodes_m=[[0,0,0], [1,0,0], [0,1,0]], triangles=[[0,1,2]])
        b = dict(nodes_m=[[x,0,0], [1+x,0,0], [x,1,0]], triangles=[[2,1,0]])
        return solve("bench", a, b, require_full=False, area_history=dict(
            times_s=times, signed_pressure_Pa=values, window_s=window))["area_history"]

    def test_sweep(self):
        # x > t in the unit simplex. The active area is (1-t)^2/2.
        r = self.read([[0,1,0], [-1,0,-1]], (.25, .75), .5)
        self.assertAlmostEqual(r["covered_m2"], .125)
        area_time = .25*.125 + (.5**3-.25**3)/6
        self.assertAlmostEqual(r["active_m2_s"], area_time)
        self.assertAlmostEqual(r["mean_duration_s"], area_time/.125)
        self.assertAlmostEqual(r["mean_active_m2"], 2*area_time)
        self.assertAlmostEqual(self.read([[0,-1,0], [1,0,1]])["active_m2_s"], 1/3)

    def test_zero_and_reversal(self):
        r = self.read([[1]*3, [-3]*3, [1]*3], times=[0,.4,1])
        self.assertAlmostEqual(r["mean_duration_s"], .25)
        self.assertEqual(self.read([[0]*3]*2)["active_m2_s"], 0.)
        self.assertIsNone(self.read([[1]*3]*2, x=2)["mean_duration_s"])

    def test_reject(self):
        for values, window in [([[0]*3]*2, (-1,1)), ([[1],[2]], (0,1))]:
            with self.assertRaises(ValueError):
                self.read(values, window)
