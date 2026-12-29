import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_switch import compare, excursion
from benchmarks.shoe_face_rates import rates
from benchmarks.shoe_face import equations, study


class Switch(unittest.TestCase):
    def test_mixed_limit(self):
        rise = np.arange(8.)+4.
        rate = rates(consistent_fraction=.35)(rise, 290.)[0]
        step = equations(rise, 290., consistent_fraction=.35)
        h = 1e-6
        slope = (step(rise+h*rate, h)[0]-step(rise-h*rate, -h)[0])/(2*h)
        np.testing.assert_allclose(slope, 0., atol=1e-8)

    def test_envelope(self):
        self.assertEqual(excursion([300., 315.], 290., [[289., 316.5], [295., 301.]]),
                         dict(above_K=1.5, below_K=1., range_K=[289., 316.5]))
        self.assertEqual(excursion([300., 315.], 320., [[319., 301.]])["above_K"], 0.)

    def test_detached(self):
        report = compare([300.]*8, .5, (1,))
        for hold in report["implicit"][0]["holds"]:
            self.assertEqual(hold["end_error_K"], 0.)
            self.assertEqual(hold["steps"][0]["inward_J"], 0.)
        for kw in (dict(samples=0), dict(subdivisions=(-1,))):
            with self.assertRaises(ValueError):
                compare([300.]*8, .5, **kw)

    def test_failures(self):
        with patch("benchmarks.shoe_switch.integrate", side_effect=RuntimeError("reference")), \
                patch("benchmarks.shoe_switch.root", side_effect=RuntimeError("implicit")):
            report = compare([300.]*8, .5, (1, 2))
        self.assertEqual(report["reference_unresolved"], "reference")
        self.assertEqual([r["holds"][0]["unresolved"] for r in report["implicit"]], ["implicit"]*2)

    def test_warm_exit(self):
        warm = study()["trials"][2]["end_K"]
        report = compare(warm, .5, (1,))
        first = report["reference"][0]
        crossing, = first["crossings"]
        self.assertFalse(crossing["entering"])
        self.assertTrue(.001 < crossing["local_s"] < .005)
        self.assertEqual(first["above_K"], 0.)
        self.assertGreater(report["implicit"][0]["holds"][0]["end_error_K"], 5.)
