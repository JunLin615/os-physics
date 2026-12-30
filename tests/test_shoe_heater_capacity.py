import unittest

import numpy as np

from benchmarks.shoe_face import heat_capacity
from benchmarks.shoe_face_rates import rates
from benchmarks.shoe_folds import dense_coupon
from benchmarks.shoe_heater_capacity import compare


class HeaterCapacity(unittest.TestCase):
    def test_capacity_and_work(self):
        # Nonuniform heating in a partly engaged state. Recover required
        # power by inverting independently assembled increments.
        mechanics, P, volume, H = dense_coupon(nodal=True)
        start = np.array([1., 8., 2., 10., 1., 11., 0., 14.])
        h = 1e-5
        _, B, area = mechanics(start)
        self.assertTrue(0 < area < .0001)
        source = np.arange(8.)
        for fraction in (0., .5, 1.):
            c = 850000.
            slope, _, _ = rates(heater_W=source, consistent_fraction=fraction,
                                volumetric_J_m3K=c)(start, 320.)
            stress_rate = (mechanics(start+h*slope)[0]-mechanics(start-h*slope)[0])/(2*h)
            stored = c/1e6*((1-fraction)*heat_capacity(P, volume, "lumped")
                            + fraction*heat_capacity(P, volume, "consistent"))@slope
            work = P.T@(volume*2e-5*(300+P@start)*stress_rate)
            np.testing.assert_allclose(stored+work, source+B@(20-start)-H@start, atol=1e-7)

    def test_replay_and_invalid_capacity(self):
        failed, row = compare(divisions=1, capacities=[0., 1e6], fractions=[.5])
        self.assertIn("unresolved", failed)
        self.assertAlmostEqual(row["heater_J"], 12.5)
        nominal, shifted = row["runs"]
        self.assertAlmostEqual(nominal["peak_excess_K"][2], 2.817233, places=5)
        self.assertAlmostEqual(shifted["durations_s"][0], .00142)
        for run in row["runs"]:
            self.assertAlmostEqual(sum(run["durations_s"][1::2]), .0025)
            self.assertAlmostEqual(sum(run["durations_s"]), .00625)
            self.assertEqual(run["peak_excess_K"][0], max(row["preparation"]["end_K"])-320)

    def test_second_pulse_witness(self):
        row, = compare(divisions=2, capacities=[1050000.], fractions=[.5])
        nominal, shifted = row["runs"]
        self.assertEqual(nominal["edge_returns"], [])
        self.assertEqual(shifted["edge_returns"], [1])
        self.assertLess(nominal["peak_excess_K"][4], -.027)
        self.assertGreater(shifted["peak_excess_K"][4], .018)
        self.assertGreater(shifted["minus_nominal"]["hot_s"][0], .00036)
