import unittest

import numpy as np

from benchmarks.solid_sampling import request
from os_physics.solid_gauges import solve


class Sampling(unittest.TestCase):
    def test_ramp(self):
        result = solve(**request())
        pair = result["pairs"]["height"]
        sampled = pair["sampled"]

        def ramp(grid, rate, tau):
            t = np.asarray(grid)
            return rate*(t-tau+tau*np.exp(-t/tau))

        sensor = ramp([.55, .95], 200, .1)
        reference = ramp([0, .1, .5], 100, .25)
        simultaneous = sensor-ramp([.55, .95], 100, .25)
        independent = sensor.mean()-reference.mean()
        self.assertAlmostEqual(sampled["indicated_strain"]*1e6, independent)
        self.assertAlmostEqual(sampled["sampling_effect"]*1e6,
                               independent-pair["indicated_strain"]*1e6)
        np.testing.assert_allclose(np.array(sampled["simultaneous_difference"])*1e6,
                                   simultaneous)
        self.assertAlmostEqual(sampled["simultaneous_std"]*1e6, simultaneous.std())
        self.assertAlmostEqual(sampled["timing_effect"]*1e6, independent-simultaneous.mean())

    def test_clock_and_mixed_response(self):
        data = request()
        data["clock_pairs_s"] = [[0,0],[.5,.75],[1,1]]
        data["gauges"]["top"].update(sample_times_s=[.75, 1.])
        del data["gauges"]["top"]["readout"]
        side = data["gauges"]["side"]
        side.update(sample_times_s=[0.])
        side["readout"]["initial_strain"] = 7e-6
        result = solve(**data)
        sampled = result["pairs"]["height"]["sampled"]
        self.assertAlmostEqual(sampled["indicated_strain"]*1e6, 143.)
        first = 50/.75
        at_break = 50-first*.25+(7+first*.25)*np.exp(-3)
        at_end = 100-200*.25+(at_break-50+200*.25)*np.exp(-1)
        np.testing.assert_allclose(np.array(sampled["simultaneous_difference"])*1e6,
                                   [100-at_break, 200-at_end])

    def test_invalid_and_partial(self):
        data = request()
        side = data["gauges"]["side"]
        del side["sample_times_s"]
        self.assertNotIn("sampled", solve(**data)["pairs"]["height"])
        for grid in ([], [.1,.1], [.5,.3], [np.nan], [-.1], [.51], [[.1]]):
            side["sample_times_s"] = grid
            with self.assertRaisesRegex(ValueError, "gauge side"):
                solve(**data)
