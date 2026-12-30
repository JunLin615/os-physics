import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.window_async import case
from os_physics.modal_design import solve


class Async(unittest.TestCase):
    def test_innovation_reference(self):
        data = case()
        windows = data["ringdown"]["windows_s"]
        # Constant nuisance per sensor. Differencing removes the intercept.
        # For the triangular kernel these increments are mutually uncorrelated.
        omega = np.sqrt(4000)
        generator = omega*np.array([[0., 1.], [-1., -.04]])
        design = np.array([np.linalg.solve(generator, expm(generator*b)-expm(generator*a))[0]
                           /(b-a) for a, b in windows])
        diff = np.diff(np.eye(8), axis=0)/np.sqrt(np.diff(np.arange(8)**2))[:, None]
        estimator = np.sqrt(20)*np.linalg.pinv(diff @ design) @ diff
        output = solve(**data)["layouts"]["pair"]["parameter_bias"]
        for label, params in data["parameter_cases"].items():
            total = 0.
            for axis, sigma in params["sample_std_m"].items():
                clock = params["sample_times_s"]
                t = np.asarray(clock[axis] if isinstance(clock, dict) else clock)
                # Integrate individual linear hat functions on each exposure.
                matrix = []
                for a, b in windows:
                    grid = np.r_[a, t[(a < t) & (t < b)], b]
                    mid = (grid[1:]+grid[:-1])/2
                    matrix.append([np.diff(grid) @ np.interp(mid, t, hat)/(b-a)
                                   for hat in np.eye(len(t))])
                total += np.linalg.norm(sigma*estimator @ matrix)**2
            self.assertAlmostEqual(output[label]["adc_rms_m_sqrt_kg"]/np.sqrt(total), 1., places=11)
        self.assertGreater(output["mixed"]["adc_rms_m_sqrt_kg"], output["common"]["adc_rms_m_sqrt_kg"])
        self.assertLess(output["mixed"]["jitter_gain"], output["common"]["jitter_gain"])

    def test_common_and_missing(self):
        data = case()
        params = data["parameter_cases"]["mixed"]
        params["sample_times_s"]["y"] = params["sample_times_s"]["x"]
        output = solve(**data)["layouts"]["pair"]["parameter_bias"]
        self.assertEqual(output["mixed"], output["common"])
        params["shared_jitter_s"] = 1.e-6
        with self.assertRaisesRegex(ValueError, "common"):
            solve(**data)
        del params["sample_times_s"]["y"]
        with self.assertRaisesRegex(ValueError, "every channel"):
            solve(**data)
