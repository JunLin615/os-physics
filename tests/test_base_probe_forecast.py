import unittest

import numpy as np

from benchmarks.base_probe_calibration import calibrated
from os_physics.base_probe_forecast import forecast
from os_physics.project import run


class Forecast(unittest.TestCase):
    def test_exact_affine_conditioning(self):
        # y = 3 x - 5 for each basis at every delay. |x-2| <= .25.
        table = dict(lower=[0., 0.], upper=[1., 1.])
        points = [dict(fraction=.5, predicted_m=[[x, 3*x-5], [x+1, 3*x-2]]) for x in (0., 4.)]
        fit = dict(interval_lower_m=[0.])
        result = forecast(table, points, [2.], [0., 1.], np.zeros((2, 2)), fit, .25, False, False)
        np.testing.assert_allclose(result["intervals_m"], [[.25, 1.75]])
        # The calibration and target chord errors each enter once.
        result = forecast(table, points, [2.], [0., 1.], np.ones((2, 2)), fit, .25, False, False)
        np.testing.assert_allclose(result["intervals_m"], [[-.25, 2.25]])

    def test_independent_root_and_no_target_observation(self):
        data = calibrated()
        probe = data["relative_probes"]["side"]
        probe.update(fit_response=True, truncation_bound=True, slide_uv=[0., -.2],
                     delay_knots_s=[-.001, -.00025, -.000125, .001])
        table = probe["response_uv"]
        table["lower"] = table["upper"] = table["values"]

        def read():
            return run(data, "base_history")["relative_probes"]["side"]["candidates"][0]["slide"]

        prior = read()
        probe["forecast"] = dict(windows_s=[[.03, .04], [.06, .09]], tolerance_m=.025e-6)
        result = read()
        self.assertEqual(result["delay_fit"], prior["delay_fit"])
        bands = result["forecast"]["all_modes"]
        self.assertEqual(bands, result["forecast"]["retained"])
        self.assertEqual(len(bands["intervals_m"]), 2)
        # Third gate from the independent analytic zero at mean z=.2917381724.
        lo, hi = bands["intervals_m"][0]
        self.assertLess(lo, -18.235473e-6)
        self.assertGreater(hi, -18.235473e-6)
        self.assertGreater(lo, -25.e-6)

    def test_shear_exclusion_cannot_exclude_full_basis(self):
        data = calibrated()
        data["count"] = 2
        probe = data["relative_probes"]["side"]
        probe.update(fit_response=True, tail_correction=True,
                     delay_knots_s=[-.001, .001],
                     forecast=dict(windows_s=[[.03, .04]], tolerance_m=.025e-6))
        row = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]["forecast"]
        self.assertEqual(row["retained"]["status"], "excluded")
        self.assertEqual(row["all_modes"]["status"], "conditional")
        lo, hi = row["all_modes"]["intervals_m"][0]
        self.assertLess(lo, -18.235473e-6)
        self.assertGreater(hi, -18.235473e-6)

    def test_invalid_forecast_inputs(self):
        data = calibrated()
        probe = data["relative_probes"]["side"]
        probe.update(fit_response=True, delay_knots_s=[-.001, .001])
        for item in (None, {}, dict(windows_s=[[.03, .04]], tolerance_m=-1.),
                     dict(windows_s=[[.09, .1]], tolerance_m=0.)):
            probe["forecast"] = item
            with self.assertRaises(ValueError):
                run(data, "base_history")
