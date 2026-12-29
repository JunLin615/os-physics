import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_face import equations
from benchmarks.shoe_face_rates import rates
from benchmarks.shoe_folds import geometry
from benchmarks.shoe_heater import compare, load


class Heater(unittest.TestCase):
    def test_face_moments(self):
        for n in (1, 2, 3):
            w = load(n, 2.5)
            xyz = np.array(geometry(n)["nodes_m"])
            self.assertAlmostEqual(sum(w), 2.5)
            np.testing.assert_allclose(w@xyz, 2.5*np.array([.02, .005, .005]))
            self.assertTrue(np.all(w[xyz[:, 0] < .02] == 0.))

    def test_rate_and_bath_ledger(self):
        source = load(1, 2.5)
        rise = np.zeros(8)
        slope, bath, area = rates(heater_W=source, consistent_fraction=.5)(rise, 320.)
        self.assertEqual(bath, 0.)
        self.assertEqual(area, 0.)
        step = equations(rise, consistent_fraction=.5)
        h = 1e-6
        residual = (step(h*slope, h)[0]-step(-h*slope, -h)[0])/(2*h)
        np.testing.assert_allclose(residual, source, atol=1e-9)
        for bad in (np.full(8, -1.), np.zeros(7), np.full(8, np.nan)):
            with self.assertRaises(ValueError):
                rates(heater_W=bad)

    def test_no_heater(self):
        result = compare(power_W=0., holds_s=[.00125], warms_K=[325.])
        self.assertEqual(result["preparation"]["end_K"], [300.]*8)
        self.assertEqual(result["pulses"][0]["reentry"], "no_hot_time_on_warm_interpolant")

    def test_failed_preparation(self):
        with patch("benchmarks.shoe_heater.integrate", side_effect=RuntimeError("step")):
            result = compare()
        self.assertEqual(result["unresolved"], "step")
        self.assertEqual(result["pulses"], [])

    def test_heater_turns_off_before_switch(self):
        result = compare(holds_s=[.00125], warms_K=[320.])
        self.assertAlmostEqual(result["heater_J"], 12.5)
        self.assertGreater(result["preparation"]["area_m2"], 0.)
        self.assertAlmostEqual(result["preparation"]["cumulative_inward_J"], 3.309537, places=5)
        row = result["pulses"][0]
        self.assertEqual(row["reentry"], "hot_at_warm_entry")
        self.assertAlmostEqual(row["peak_excess_K"][-1], 2.427182, places=5)
