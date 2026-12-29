import math
from unittest import TestCase
from os_physics import solve
from benchmarks.settling import compare


class Exponential(TestCase):
    def test_step(self):
        r = solve(dict(kind="thermal",integrator="exponential",power_W=[10,0],fixed_K={"1":300},
                       links=[[0,1,2]], convection=[[0,2,300]], initial_K=[300,300],
                       capacity_J_K=[4,0],times_s=[0,1,4]))
        self.assertAlmostEqual(r["temperature_K"][0],300+2.5*(1-math.exp(-4)))
        self.assertAlmostEqual(r["sink_W"][1],5*(1-math.exp(-4)))
        self.assertAlmostEqual(r["intervals"][0]["sink_J"],5/math.e)
        for step in r["intervals"]:
            self.assertAlmostEqual(step["imbalance_J"],0)

    def test_isolated(self):
        r = solve(dict(kind="thermal",integrator="exponential",power_W=[0],extra_power_W=[[4],[0]],
                       initial_K=[300],capacity_J_K=[2],times_s=[0,1,3]))
        self.assertEqual(r["history_K"],[[300],[302],[302]])

    def test_mount(self):
        for name in ("direct","post"):
            row = compare(name,1,"exponential")
            self.assertLess(row["max_error_rad"],1e-12)
            self.assertTrue(0 <= row["timing_error_s"] < .25)
