import unittest

from benchmarks.fixture_dynamic import exposure
from benchmarks.fixture_feedback import study
from benchmarks.fixture_live import transient


class VelocityExposure(unittest.TestCase):
    def test_parabola(self):
        # Signed angle (t-1)^2 over a clipped window symmetric about 1.
        history = [dict(time_s=t, tilt_nrad=(t-1)**2, tilt_rate_nrad_s=2*(t-1))
                   for t in (0., .75, 2.)]
        row = exposure(history, .5, 1.5)
        self.assertAlmostEqual(row["mean_nrad"], 1/12)
        self.assertEqual(row["min_nrad"], 0.)
        self.assertEqual(row["max_nrad"], .25)
        self.assertEqual(row["endpoint_mismatch_nrad"], 0.)
        for bad in ((-.1, 1.), (1., 2.1), (.5, .5)):
            with self.assertRaises(ValueError):
                exposure(history, *bad)

    def test_damped_step(self):
        source = study("P1", trilinear=True, include_temperature=True, heater_W=1.e-5)
        run = transient(source, 1, 6e-6, mass="consistent", density=2700., beta_s=1.e-8)
        first, last = run["history"]
        self.assertEqual(first["tilt_rate_nrad_s"], 0.)
        avg = run["dynamic_exposure"]
        self.assertLess(avg["endpoint_mismatch_nrad"], 1.e-9)
        # Constant acceleration from rest moves one third of the final change on average.
        self.assertAlmostEqual(avg["mean_nrad"], (2*first["tilt_nrad"]+last["tilt_nrad"])/3, 9)
        self.assertNotAlmostEqual(avg["mean_nrad"], run["mean_nrad"], 6)
