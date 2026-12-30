import unittest

import numpy as np
from scipy.integrate import quad

from os_physics.fin import solve


class FinSensor(unittest.TestCase):
    def test_exact_modal_resonance(self):
        t = np.array([0., .05, .13, 1., 3.])
        r = .1*(np.pi/2)**2+.2
        for beta in (r, np.nextafter(r, 0.), np.nextafter(r, np.inf)):
            probe = dict(lag_s=1/beta, initial_K=298., modes=8)
            y = solve(t, np.full_like(t, 300.), 1., .5, .1, .2, 300., 300., [2.],
                      thermometer=probe)["thermometer"]
            expected = 300+np.exp(-r*t)*(-2+np.sqrt(2.)*r*t)
            np.testing.assert_allclose(y["indicated_K"], expected, rtol=0., atol=1e-12)
            self.assertEqual(max(y["truncation_K"]), 0.)

    def test_quadrature_of_image_solution(self):
        t = np.array([0., .1, .3, .8])
        a = np.array([2., -1., .5, 3.])
        lag = .18
        def field(x):
            # Insert x on its linear boundary segment, discard the future.
            mask = t < x
            times = np.r_[t[mask], x]
            values = np.r_[a[mask], np.interp(x, t, a)]
            return solve(times, values, 1., .24, .13, .7, 0., .4, [.2], image_pairs=2)["temperature_K"][-1]
        expected = -.1*np.exp(-t[-1]/lag)+quad(
            lambda x: field(x)*np.exp((x-t[-1])/lag)/lag, 0., t[-1],
            points=t[1:-1], epsabs=1e-9)[0]
        for modes in (4, 64, 2048):
            probe = dict(lag_s=lag, initial_K=-.1, modes=modes)
            y = solve(t, a, 1., .24, .13, .7, 0., .4, [.2], thermometer=probe)["thermometer"]
            self.assertLess(abs(y["indicated_K"][-1]-expected), y["radius_K"][-1])
        self.assertLess(abs(y["indicated_K"][-1]-expected), 1e-8)

    def test_constant_and_errors(self):
        t = np.array([0., .4, 1.])
        probe = dict(lag_s=.2, initial_K=305., initial_error_K=.3)
        y = solve(t, np.full_like(t, 305.), 1., .3, .1, 0., 300., 305.,
                  boundary_error_K=.1, thermometer=probe)["thermometer"]
        np.testing.assert_allclose(y["indicated_K"], 305.)
        np.testing.assert_allclose(y["radius_K"], .1+.2*np.exp(-5*t))
        with self.assertRaises(ValueError):
            solve(t, t, 1., .3, .1, 0., 0., 0., thermometer=dict(probe, modes=0))

    def test_interval_means_at_resonance(self):
        rate = np.pi**2/4
        t = np.array([0., 1e-6, .1, .2, 2., 5.])
        sensor = dict(lag_s=1/rate, initial_K=-1.)
        y = solve(t, t*0., 1., .5, 1., 0., 0., 0., [2.], thermometer=sensor)["thermometer"]
        for (a, b), mean in zip(zip(t, t[1:]), y["interval_mean_K"], strict=True):
            ref = quad(lambda x: np.exp(-rate*x)*(-1+np.sqrt(2.)*rate*x), a, b)[0]/(b-a)
            self.assertAlmostEqual(mean, ref, places=12)

    def test_subdivision_preserves_driven_mean(self):
        def reading(t):
            return solve(t, .1+2*t, 1., .65, .8, .3, 0., .7, [.1, -.2],
                         thermometer=dict(lag_s=.37, initial_K=.4, modes=64))["thermometer"]
        single = reading(np.array([0., 2.]))
        t = np.array([0., .00001, .01, .2, .7, 1.94, 2.])
        many = reading(t)
        avg = np.diff(t)@many["interval_mean_K"]/2
        self.assertAlmostEqual(avg, single["interval_mean_K"][0], places=12)
        self.assertAlmostEqual(many["indicated_K"][-1], single["indicated_K"][-1], places=12)
        self.assertGreater(abs(avg-np.mean(single["indicated_K"])), .01)

    def test_short_exposure_uncertainty(self):
        result = solve([0., 1e-18], [0., 0.], 1., .5, 1., .1, 0., 0.,
                       boundary_error_K=1., thermometer=dict(lag_s=1., initial_K=0.))
        self.assertAlmostEqual(result["thermometer"]["interval_radius_K"][0]/1e-18, .5)

    def test_equal_lags_cancel(self):
        # Zero starts. The sensor and the linear thermal operator commute.
        t = np.array([0., .1, .32, .95, 1.3, 3.])
        a = np.array([300., 301., 299., 302., 300., 300.])
        args = t, a, 1., .38, .25, .3, 300., 300.
        ref = solve(*args, image_pairs=8)
        for lag in (.1, .9):
            probe = dict(lag_s=lag, initial_K=300., modes=2048)
            opt = dict(boundary_lag_s=lag, thermometer=probe, image_pairs=8)
            direct = solve(*args, **opt)
            grid = solve(*args, **opt, clock_Hz=100)
            np.testing.assert_allclose(direct["temperature_K"], grid["temperature_K"],
                                       rtol=0., atol=1e-11)
            predicted = direct["thermometer"]
            diff = abs(np.subtract(predicted["indicated_K"], ref["temperature_K"]))
            self.assertTrue(np.all(diff <= predicted["radius_K"]))
            self.assertLess(max(diff), 1e-6)
            self.assertGreater(max(abs(np.subtract(direct["temperature_K"], ref["temperature_K"]))), .1)

    def test_inverse_constant_ramp(self):
        t = np.array([0., .2, 1., 3.])
        def run(a, lag):
            return solve(t, a, 1., .2, .1, .2, 0., .2, [1.], boundary_lag_s=lag,
                         thermometer=dict(lag_s=.3, initial_K=.4))
        x, y = run(t*2, .5), run(t*2+1, 0.)
        for key in ("indicated_K", "interval_mean_K"):
            np.testing.assert_allclose(x["thermometer"][key], y["thermometer"][key],
                                       rtol=0., atol=1e-12)
        with self.assertRaises(ValueError):
            run(t, -.01)

    def test_sine_cancellation_with_shifting_slopes(self):
        t = np.array([0., .1, .11, .25, .6, .8, 1.3])
        a = np.array([2., -1., 4., 5., -2., .4, -.2])
        for d in (.0001, .24, .9):
            def reading(n):
                return solve(t, a, 1., d, .2, 1.3, 0., .4, boundary_lag_s=.1,
                             thermometer=dict(lag_s=.27, initial_K=-.3, modes=n))["thermometer"]
            coarse, fine = reading(16), reading(4096)
            for key, radius in (("indicated_K", "radius_K"), ("interval_mean_K", "interval_radius_K")):
                diff = abs(np.subtract(coarse[key], fine[key]))
                self.assertTrue(np.all(diff <= np.add(coarse[radius], fine[radius])+1e-12))
            ratio = coarse["truncation_factor_s"]/coarse["absolute_factor_s"]
            if d < .001:
                self.assertEqual(ratio, 1.)
            else:
                self.assertLess(ratio, .4)

    def test_large_loss_keeps_absolute_bound(self):
        y = solve([0., 1.], [0., 1.], 1., .9, .01, 100., 0., 0.,
                  thermometer=dict(lag_s=.2, initial_K=0., modes=4))["thermometer"]
        self.assertEqual(y["truncation_factor_s"], y["absolute_factor_s"])

    def test_indicated_input_band(self):
        t = np.array([0., .002, .01, .08, .3, 1., 4.])
        for lag in (0., .03, .2, .5):
            def run(a, **kw):
                return solve(t, a, 1., .25, .2, .1, 0., 0., boundary_lag_s=lag,
                             thermometer=dict(lag_s=.2, initial_K=0., modes=512), **kw)
            for start in (0., .1):
                case = run(t*0., indication_error_K=.1, indication_start_error_K=start)
                ref = run([start, -.1, .1, -.1, .1, -.1, .1])
                for x, y, key, radius in (
                        (case, ref, "temperature_K", "radius_K"),
                        (case["thermometer"], ref["thermometer"], "indicated_K", "radius_K"),
                        (case["thermometer"], ref["thermometer"], "interval_mean_K", "interval_radius_K")):
                    self.assertTrue(np.all(np.abs(y[key]) <= np.add(x[radius], y[radius])+1e-12))
                if lag == .2 and not start:
                    self.assertLess(max(case["thermometer"]["indication_radius_K"]), .1)
                    self.assertGreater(max(case["indication_radius_K"]), .2)
        with self.assertRaises(ValueError):
            run(t*0., indication_error_K=.1, indication_start_error_K=.2)

    def test_free_windows_preserve_ticks(self):
        windows = [[.25, 1.93], [.12, .18], [0., 2.], [.25, 1.93]]
        t = np.array([0., .1, .6, 2.])
        probe = dict(lag_s=.2, initial_K=299.6, modes=256)
        args = (t, 300+2*t, 1., .4, 1., .5, 304+2*t, 300.)
        original = solve(*args, clock_Hz=10, thermometer=probe)
        result = solve(*args, clock_Hz=10, thermometer=dict(probe, windows_s=windows))
        rows = result["thermometer"].pop("windows")
        self.assertEqual(result, original)
        self.assertEqual(rows[0], rows[-1])
        for (left, right), row in zip(windows, rows, strict=True):
            self.assertLess(abs(299.6+left+right-row["mean_K"]), row["radius_K"])

    def test_window_radii_and_domain(self):
        t = np.array([0., 1., 3.])
        def run(windows):
            return solve(t, 300+t, 1., .5, .1, .3, 300., 300., boundary_lag_s=.1,
                         ambient_error_K=[.3, .2, .1], indication_error_K=.1,
                         thermometer=dict(lag_s=.2, initial_K=301., windows_s=windows))["thermometer"]
        for windows in ([[0., 1.], [1., 3.]], [[0., 2.], [2., 3.]]):
            rows = run(windows+[[0., 3.]])["windows"]
            for key in ("mean_K", "radius_K"):
                self.assertAlmostEqual(sum((r["end_s"]-r["start_s"])*r[key] for r in rows[:2]),
                                       3*rows[-1][key])
        for bad in ([], [[0., 4.]], [[1., 1.]], [[-1., 0.]], [0., 1.]):
            with self.assertRaises(ValueError):
                run(bad)

    def test_trigger_on_uniform_decay(self):
        # Constant rod, freely decaying sensor. Check both directions
        # against the exact mean, including a large shift.
        lag = .125
        for shift in (.0001, .1, .5):
            probe = dict(lag_s=lag, initial_K=304., windows_s=[[.5, 1.5]], window_shift_s=shift)
            r = solve([0., 2.], [300.]*2, 1., .5, .1, .1, 300., 300., thermometer=probe)
            row, = r["thermometer"]["windows"]
            for z in (-shift, shift):
                exact = 300+4*lag*np.exp(-(.5+z)/lag)*(-np.expm1(-1/lag))
                self.assertLessEqual(abs(row["mean_K"]-exact), row["radius_K"]+1e-12)
            if shift < .001:
                self.assertLess(row["shift_radius_K"], 8e-6)

    def test_trigger_coverage(self):
        def run(shift):
            probe = dict(lag_s=.2, initial_K=300., windows_s=[[.25, 1.75]], window_shift_s=shift)
            return solve([0., 1., 2.], [300., 305., 299.], 1., .5, .1, .3, [302., 304., 310.],
                         300., boundary_lag_s=.1, indication_error_K=.2, ambient_error_K=.1,
                         thermometer=probe)["thermometer"]["windows"][0]
        a, b = run(0.), run(.25)
        self.assertEqual(a["mean_K"], b["mean_K"])
        self.assertAlmostEqual(b["radius_K"], a["radius_K"]+b["shift_radius_K"])
        for shift in (.251, -.1, np.inf):
            with self.assertRaises(ValueError):
                run(shift)

    def test_common_window_shift(self):
        windows = [[.1, .8], [.2, .9], [.1, .8], [.1, .6]]
        def run(pairs):
            probe = dict(lag_s=.25, initial_K=302., windows_s=windows,
                         window_pairs=pairs, window_shift_s=.05, initial_error_K=.1)
            return solve([0., 1.], [300.]*2, 1., .5, .1, 0., 300., 300., thermometer=probe)["thermometer"]
        result = run([[0, 1], [1, 0], [0, 2], [0, 3]])
        a, b, same, nested = result["contrasts"]
        self.assertEqual(same["radius_K"], 0.)
        self.assertEqual(same["difference_K"], 0.)
        self.assertAlmostEqual(a["difference_K"], -b["difference_K"])
        self.assertLess(a["radius_K"], sum(w["radius_K"] for w in result["windows"][:2]))
        for row in (a, b, nested):
            for shift in np.linspace(-.05, .05, 11):
                for start in (1.9, 2.1):
                    def exact(i):
                        l, r = windows[i]
                        return start*(np.exp(-4*(l+shift))-np.exp(-4*(r+shift)))/(4*(r-l))
                    i, j = row["windows"]
                    self.assertLessEqual(abs(exact(i)-exact(j)-row["difference_K"]), row["radius_K"])
        for bad in ([], [[0, 4]], [[True, 2]], [[0]]):
            with self.assertRaises(ValueError):
                run(bad)

    def test_rate_and_phase_on_one_clock(self):
        spans = [[.1, .7], [.35, .7], [.1, .7]]
        def run(ppm):
            sensor = dict(lag_s=.125, initial_K=305., windows_s=spans, window_pairs=[[0, 1], [0, 2]],
                          window_shift_s=.01, window_rate_ppm=ppm)
            return solve([0., 1.], [300.]*2, 1., .5, .1, .3, 300., 300.,
                         thermometer=sensor)["thermometer"]
        for rho in (.0001, .02, .25):
            out = run(rho*1e6)
            pair, same = out["contrasts"]
            self.assertEqual(same["clock_radius_K"], 0.)
            for r in np.linspace(-rho, rho, 11):
                for offset in (-.01, 0., .01):
                    exact = []
                    for w, (a, b) in zip(out["windows"], spans):
                        l, h = (1+r)*np.array([a, b])+offset
                        value = 5*(np.exp(-8*l)-np.exp(-8*h))/(8*(h-l))
                        exact.append(value)
                        self.assertLessEqual(abs(value+300-w["mean_K"]), w["radius_K"])
                    self.assertLessEqual(abs(exact[0]-exact[1]-pair["difference_K"]), pair["radius_K"])
        for bad in (-1., 1e6, 500000.):
            with self.assertRaises(ValueError):
                run(bad)
