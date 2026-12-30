import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.panel_layer_bound import _gap, _kernel, bracket
from benchmarks.panel_layer_null import compare


class LayerBound(unittest.TestCase):
    def test_local_geometry(self):
        self.assertAlmostEqual(quad(_kernel, 0., .2, points=[.09, .11])[0],
                               1-(np.exp(-9)-np.exp(-11))/2)
        for z in (1.e-6, .009, .02, 1., 40.):
            exact = quad(lambda u: u*np.expm1(-z)-np.expm1(-u*z), 0., 1.)[0]
            self.assertAlmostEqual(_gap(z)/exact, 1., 8)

    def test_contains_modal_comparison(self):
        row = compare(16, 7, 8, (3, 11))
        for steps, key in zip(row["steps"], ("first_K", "second_K")):
            previous = [-np.inf, np.inf]
            for parts in (1, 4, 16):
                report = bracket(16, 7, 8, steps, (.2, .8), parts)
                low, high = report["sampling_uK"]
                self.assertGreaterEqual(low, previous[0])
                self.assertLessEqual(high, previous[1])
                previous = [low, high]
                for w in (.2, .5, .8):
                    actual = 1e6*np.dot([1-w, w], np.subtract(row[key], row["grid_K"]))
                    self.assertLess(low, actual)
                    self.assertGreater(high, actual)
        with self.assertRaises(ValueError):
            bracket(16, 7, 8, 0)

    def test_graded_against_solver(self):
        from benchmarks.panel_layer_bound import schedule
        from benchmarks.panel_layer_pulse import pulse, solve
        n = 8
        request = pulse(12, 7, 4, n)
        hot, cold = schedule(n, True)
        request["times_s"] = np.r_[hot, .1+cold[1:]].tolist()
        rows = solve(request)["grid_probes"]
        for name, weight in (("half", 1.), ("strip", .5)):
            row = rows[name]
            actual = 1e6*(row["windows"][0]["mean_K"]-300.
                          -row["grid_modal"]["windows"][0]["mean_rise_K"])
            result = bracket(12, 7, 4, n, (weight, weight), 16, graded=True)
            lo, hi = result["sampling_uK"]
            self.assertLess(lo, actual)
            self.assertGreater(hi, actual)
            self.assertGreater(result["phase_absolute_upper_uK"], abs(actual))
        with self.assertRaises(ValueError):
            schedule(1, True)
