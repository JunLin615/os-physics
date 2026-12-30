import unittest

from benchmarks.panel_ramp_clock import average, request
from os_physics.probe_step import fit_windows, solve


class Ramp(unittest.TestCase):
    def test_independent_time_reference(self):
        self.assertTrue(solve(request())["feasible_witness"])
        self.assertTrue(solve(request(1.04))["excluded"])
        self.assertTrue(solve(request(1.04, .00208))["feasible_witness"])
        self.assertTrue(solve(request(rise_s=0.))["excluded"])
        with self.assertRaises(ValueError):
            solve(request(rise_s=-1.))

    def test_both_edges_and_points(self):
        r = request()["record"]
        windows = [(-.001, .004), (-.001, .001), (0., .002), (.002, 0.),
                   (.001, 0.), (-.002, 0.), (.002, .001)]
        r["windows_s"] = [[[t]*2, [h]*2] for t, h in windows]
        out = fit_windows(r, .003, .001, .75, .002)
        for (a, b), (t, h) in zip(out["responses"], windows):
            v = .75*average(.0025, t, h, .002)+.25*average(.0045, t, h, .002)
            self.assertLessEqual(a-1e-15, v)
            self.assertLessEqual(v, b+1e-15)
            self.assertLess(b-a, 1e-14)

    def test_initial_paths_and_dip(self):
        self.assertTrue(solve(request(preload=True))["feasible_witness"])
        self.assertTrue(solve(request(preload=True, reset=True))["excluded"])
        r = request()["record"]
        r["windows_s"][0] = [[0., .002], [0., .0001]]
        common = dict(record=r, mean_s=.003, spread_s=.001, weight=.75, rise_s=.002)
        with self.assertRaises(ValueError):
            fit_windows(**common, initial_fractions=[1., 1.1])
        a, b = fit_windows(**common, initial_fractions=[.4, .1])["responses"][0]
        def sample(t, h):
            return (.75*average(.0025, t, h, .002, .4)
                    +.25*average(.0045, t, h, .002, .1))
        self.assertLess(sample(.0005, 0), min(sample(0, 0), sample(.002, .0001)))
        for t in (0., .0005, .001, .002):
            for h in (0., .00003, .0001):
                self.assertLessEqual(a, sample(t, h))
                self.assertLessEqual(sample(t, h), b)
