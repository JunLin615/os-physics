from math import exp, fsum
import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_schedule import schedule
from benchmarks.shoe_face_rates import integrate


class SwitchTimes(unittest.TestCase):
    def test_exact_exponential(self):
        def rates(rise, bath):
            derivative = (bath-300-rise)/.02
            return derivative, derivative.sum(), 0.
        with patch("benchmarks.shoe_face_rates.rates", return_value=rates):
            rows = schedule([300.]*8)
        self.assertEqual(len(rows), 9)
        for row in rows:
            self.assertAlmostEqual(fsum(row["durations_s"]), .075)
            t = 300.
            for duration, bath in zip(row["durations_s"], [290, 320, 290]):
                t = bath+(t-bath)*exp(-duration/.02)
            final = row["final"]
            self.assertAlmostEqual(final["end_K"][0], t, places=7)
            self.assertAlmostEqual(final["cumulative_inward_J"], 8*(t-300), places=6)
            self.assertEqual(final["hot"]["duration_s"][0], 0.)
        self.assertGreater(rows[2]["minus_nominal"]["inward_J"], 0.)

    def test_nominal_failure(self):
        calls = []
        def run(*args, **kwargs):
            calls.append(kwargs["hold_s"])
            if len(calls) == 1:
                kwargs["completed"]({"bath_K": 290})
                raise RuntimeError("switch failed")
            return integrate(*args, **kwargs)
        with patch("benchmarks.shoe_schedule.integrate", run), patch(
                "benchmarks.shoe_face_rates.rates",
                return_value=lambda x,b: (np.zeros_like(x), 0., 0.)):
            rows = schedule([300.]*8)
        self.assertEqual(len(rows[0]["holds"]), 1)
        self.assertNotIn("final", rows[0])
        self.assertEqual(len(rows[-1]["holds"]), 3)
        self.assertNotIn("minus_nominal", rows[-1])

    def test_ordering(self):
        for error in (-.001, .0125, np.inf):
            with self.assertRaises(ValueError):
                schedule([300.]*8, offset_s=error)
        for holds in ([.1, .1], [.1, 0., .1]):
            with self.assertRaises(ValueError):
                integrate([300.]*8, hold_s=holds)
