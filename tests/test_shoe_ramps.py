import unittest

import numpy as np

from benchmarks.shoe_face_rates import rates
from benchmarks.shoe_ramps import compare, difference


class Ramps(unittest.TestCase):
    def test_crossing_and_jump(self):
        a = [dict(end_s=1., start_W=[0., 1.], end_W=[2., 1.])]
        b = [dict(end_s=.25, start_W=[1., 0.], end_W=[1., 0.]),
             dict(end_s=1., start_W=[1., 2.], end_W=[1., 2.])]
        self.assertAlmostEqual(difference(a, b), 1.5)
        self.assertAlmostEqual(difference(b, a), 1.5)
        self.assertEqual(difference(b, b), 0.)
        with self.assertRaises(ValueError):
            difference(a, b[:1])

    def test_interpolated_heater(self):
        x = np.ones(8)
        ramp = rates(heater_W=x, heater_end_W=3*x)
        np.testing.assert_allclose(ramp(x, 310., .25)[0], rates(heater_W=1.5*x)(x, 310.)[0])
        with self.assertRaises(ValueError):
            rates(heater_end_W=-x)

    def test_event_load(self):
        avg, timed = compare()["runs"]
        for run in (avg, timed):
            self.assertEqual(run["status"], "within_source_tolerance")
            row = run["iterations"][-1]
            self.assertGreater(row["deposited_J"], 0.)
            self.assertAlmostEqual(row["deposited_J"], row["loss"]["dissipated_J"], delta=1e-14)
        self.assertEqual(avg["iterations"][0]["states_K"], timed["iterations"][0]["states_K"])
