import math
import unittest

from os_physics.thermal import solve


class Thermal(unittest.TestCase):
    def test_series_contact(self):
        r = solve(power_W=[6, 0, 0], links=[[0, 1, 3], [1, 2, 1.5]], fixed_K={"2": 300})
        self.assertEqual(r["temperature_K"], [306, 304, 300])
        self.assertEqual(r["link_W"], [6, 6])
        self.assertEqual(r["sink_W"], [0, 0, 6])

    def test_variable_conductance(self):
        # Integral of G=1+0.02*(T-300) over [300,310].
        r = solve(power_W=[11, 0], links=[[1, 0, 1, .02, 300]], fixed_K={1: 300})
        self.assertAlmostEqual(r["temperature_K"][0], 310)
        self.assertAlmostEqual(r["link_W"][0], -11)

    def test_combined_loss(self):
        q = .8 * .1 * 5.670374419e-8 * (400**4 - 290**4) + 2 * 100
        r = solve(power_W=[q], convection=[[0, 2, 300]], radiation=[[0, .8, .1, 290]])
        self.assertAlmostEqual(r["temperature_K"][0], 400)
        self.assertAlmostEqual(r["environment_W"][0], q)

    def test_heating(self):
        r = solve(power_W=[4], capacity_J_K=[2], initial_K=[300], times_s=[0, 1, 3])
        self.assertEqual(r["history_K"], [[300], [302], [306]])

    def test_cooling_refinement(self):
        def error(n):
            r = solve(power_W=[0], capacity_J_K=[4], initial_K=[310],
                      times_s=[2*i/n for i in range(n+1)], convection=[[0, 2, 300]])
            return abs(r["temperature_K"][0] - 300 - 10 / math.e)
        self.assertLess(error(100), .55 * error(50))
        self.assertLess(error(100), .019)

    def test_missing_inputs(self):
        with self.assertRaisesRegex(ValueError, "unanchored"):
            solve(power_W=[1, 0], fixed_K={1: 300})
        with self.assertRaisesRegex(ValueError, "capacity"):
            solve(power_W=[1], times_s=[0, 1], initial_K=[300], capacity_J_K=[0])
        with self.assertRaisesRegex(ValueError, "emissivity"):
            solve(power_W=[1], radiation=[[0, 1.1, 2, 300]])
