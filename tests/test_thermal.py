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


class Cartesian(unittest.TestCase):
    def test_two_materials(self):
        # Across 2 m, resistances 1/2 + 1/4 + 1/4 (convection) per m².
        r = solve(grid=dict(shape=[1, 1, 2], spacing_m=[2, 3, 1], k_W_mK=[2, 4],
                            origin_m=[1, 2, 3], faces={"z-": {"temperature_K": 310},
                            "z+": {"h_W_m2K": 4, "ambient_K": 300}}))
        self.assertEqual(r["grid"]["centers_m"], [[2, 3.5, 3.5], [2, 3.5, 4.5]])
        self.assertAlmostEqual(r["temperature_K"][0], 307.5)
        self.assertAlmostEqual(r["temperature_K"][1], 303.75)
        self.assertAlmostEqual(r["link_W"][0], 60)
        self.assertAlmostEqual(sum(r["environment_W"]), 0)

    def test_generation_refinement(self):
        def error(n):
            r = solve(grid=dict(shape=[1, n, 1], spacing_m=[.1, 1/n, .2], k_W_mK=5,
                                generation_W_m3=100, faces={"y-": {"temperature_K": 300}}))
            self.assertAlmostEqual(sum(r["environment_W"]), 2)
            return max(abs(t - (300 + 10*y*(2-y)))
                       for t, (_, y, _) in zip(r["temperature_K"], r["grid"]["centers_m"]))
        self.assertAlmostEqual(error(8) / error(16), 4)
        self.assertAlmostEqual(error(16), 10 / (4*16**2))

    def test_flux_and_power(self):
        r = solve(grid=dict(shape=[2, 1, 1], spacing_m=[1, 1, 1], k_W_mK=1,
                            capacity_J_m3K=10, faces={"x+": {"flux_W_m2": 2}}),
                  power_W=[1, 0], initial_K=[300, 300], times_s=[0, 1])
        self.assertAlmostEqual((sum(r["temperature_K"]) - 600) * 10, 3)

    def test_bad_faces(self):
        with self.assertRaisesRegex(ValueError, "unknown faces"):
            solve(grid=dict(shape=[1, 1, 1], spacing_m=[1, 1, 1], k_W_mK=10,
                            faces={"bottom": {"temperature_K": 300}}))

    def test_small_power_large_resistance(self):
        r = solve(power_W=[1e-12, 0], links=[[0, 1, 1e-13]], fixed_K={1: 300})
        self.assertAlmostEqual(r["temperature_K"][0], 310)


class PulseAndContact(unittest.TestCase):
    def test_contact(self):
        # Per square metre, 2 K/W of bulk plus 3 K/W contact.
        grid = dict(shape=[2, 1, 1], spacing_m=[1, 2, 3], k_W_mK=1,
                    faces={"x-": {"temperature_K": 310}, "x+": {"temperature_K": 300}})
        self.assertAlmostEqual(solve(grid=grid)["link_W"][0], 30)
        grid.update(contacts=[[1, 0, 3]])
        r = solve(grid=grid)
        self.assertAlmostEqual(r["link_W"][0], 12)
        self.assertEqual(r["temperature_K"], [309, 301])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            solve(grid=dict(grid, contacts=[[1, 0, 3], [0, 1, 3]]))
        with self.assertRaisesRegex(ValueError, "adjacent"):
            solve(grid=dict(grid, shape=[3, 1, 1], contacts=[[0, 2, 3]]))

    def test_pulse_energy(self):
        args = dict(power_W=[1, 1], initial_K=[300, 300], capacity_J_K=[2, 0],
                    times_s=[0, 1, 3], fixed_K={1: 300},
                    links=[[0, 1, 1]], convection=[[0, 1, 300]])
        r = solve(**args, extra_power_W=[[3, 0], [-1, 0]])
        self.assertAlmostEqual(r["history_K"][1][0], 301)
        self.assertAlmostEqual(r["temperature_K"][0], 300 + 1/3)
        first, second = r["intervals"]
        self.assertEqual(first, dict(input_J=5, environment_J=1, sink_J=2,
                                     stored_J=2, imbalance_J=0))
        self.assertAlmostEqual(second["imbalance_J"], 0)
        self.assertAlmostEqual(second["stored_J"], -4/3)
        with self.assertRaisesRegex(ValueError, "interval"):
            solve(**args, extra_power_W=[[1, 0]])


class Conductivity(unittest.TestCase):
    bar = dict(nodes=[0, 1], area_m2=.01, length_m=.1,
               temperature_K=[300, 310, 320, 330],
               k_W_mK=[10, 30, 30, 40], source="synthetic")

    def test_integral(self):
        # 0.1 * (10*20 + 10*30) W, midpoint evaluation would give 60 W.
        r = solve(power_W=[0, 50], fixed_K={0: 300}, bars=[self.bar])
        self.assertAlmostEqual(r["temperature_K"][1], 320)
        self.assertAlmostEqual(r["link_W"][0], -50)
        self.assertEqual(r["bar_sources"], ["synthetic"])

    def test_range(self):
        with self.assertRaisesRegex(ValueError, "range"):
            solve(power_W=[0, 500], fixed_K={0: 300}, bars=[self.bar])
        with self.assertRaisesRegex(ValueError, "range"):
            solve(power_W=[0, 10], fixed_K={0: 299}, bars=[self.bar])
        with self.assertRaisesRegex(ValueError, "increasing"):
            solve(power_W=[0, 10], fixed_K={0: 300},
                  bars=[dict(self.bar, temperature_K=[300, 305, 304, 310])])
