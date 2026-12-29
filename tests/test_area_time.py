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


class Common(unittest.TestCase):
    def pair(self, x, y, times=(0.,1.)):
        a = dict(nodes_m=[[0,0,0],[1,0,0],[0,1,0]], triangles=[[0,1,2]])
        b = dict(a, triangles=[[0,2,1]])
        return solve("bench", a, b, area_history=dict(times_s=[0.,1.], window_s=[0.,1.],
                     signed_pressure_Pa=x), b_history=dict(times_s=times,
                     signed_pressure_Pa=y))["area_history"]

    def test_equal_duration_opposite_phases(self):
        r = self.pair([[1]*3,[-1]*3], [[-1]*3,[-.5]*3,[1]*3], [0,.25,1])
        self.assertAlmostEqual(r["active_m2_s"], .25)
        self.assertAlmostEqual(r["b_m2_s"], .25)
        self.assertAlmostEqual(r["both_m2_s"], 0.)
        self.assertAlmostEqual(r["disagreement_m2_s"], .5)

    def test_crossing_contours(self):
        # x>t and y>t intersect in a triangle with legs max(1-2t,0).
        x = [[0,1,0],[-1,0,-1]]
        y = [[0,0,1],[-1,-1,0]]
        r = self.pair(x, y)
        self.assertAlmostEqual(r["both_m2_s"], 1/12)
        self.assertAlmostEqual(r["disagreement_m2_s"], 1/6)
        self.assertAlmostEqual(self.pair(x,x)["disagreement_m2_s"], 0.)
        self.assertEqual(self.pair(x,[[0]*3]*2)["both_m2_s"], 0.)
        with self.assertRaises(ValueError):
            self.pair(x, y, [.1,1.])
