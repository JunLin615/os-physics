import json
from pathlib import Path
import unittest

import numpy as np
from scipy.integrate import quad

import os_physics
from os_physics.fin import _moments, solve


class Fin(unittest.TestCase):
    def test_ramp_against_spatial_series(self):
        t = np.array([0., .01, .65, 1., 2., 5.])
        q = (np.arange(8000)+.5)*np.pi
        for loss in (0., 1e-17, .2, 100.):
            result = solve(t, 300+t, 1., .4, 1., loss, 300., 300., image_pairs=16)
            # Lift boundary with the steady unit profile, then integrate
            # the constant forcing for the homogeneous eigenfunctions.
            steady = np.cosh(np.sqrt(loss)*.6)/np.cosh(np.sqrt(loss))
            rate = q*q+loss
            ref = [s*steady+np.sum(2*q*np.sin(.4*q)*np.expm1(-rate*s)/rate**2) for s in t]
            np.testing.assert_allclose(result["boundary_rise_K"], ref, atol=1e-11, rtol=0.)

    def test_small_loss_and_repeated_images(self):
        for loss in (0., 1e-18, 9.99e-5, .000101, 1.):
            m, p = _moments(np.array([1.]), .5, 1., loss)
            def kernel(t):
                return .5*np.exp(-.0625/t-loss*t)/np.sqrt(4*np.pi*t**3)
            self.assertAlmostEqual(quad(kernel, 0., 1.)[0], m[0], places=11)
            self.assertAlmostEqual(quad(lambda t: t*kernel(t), 0., 1.)[0], p[0], places=11)

    def test_tail_and_initial_modes(self):
        t = np.array([0., .2, .35, 1., 2., 5.])
        for pairs in (1, 2, 8):
            r = solve(t, np.full_like(t, 305.), 1., .75, 1., 0., 300., 305.,
                      initial_modes_K=[0., -1.], image_pairs=pairs)
            exact = 305-np.sin(1.5*np.pi*.75)*np.exp(-(1.5*np.pi)**2*t)
            self.assertTrue(np.all(abs(exact-r["temperature_K"]) <= np.array(r["radius_K"])+1e-12))

    def test_boundary_tail_alone(self):
        t = [0., .1, 1., 2., 5.]
        values = [301., 295., 310., 294., 300.]
        def run(n):
            return solve(t, values, 1., .6, 1., .1, 300., 300., image_pairs=n)
        a, b = run(1), run(20)
        self.assertTrue(np.all(abs(np.subtract(a["temperature_K"], b["temperature_K"]))
                               <= np.array(a["radius_K"])+1e-12))

    def test_dispatch_and_checks(self):
        data = json.loads((Path(__file__).resolve().parents[1]/"examples/fin.json").read_text())
        out = os_physics.solve(data)
        self.assertEqual(out["metadata"], data["metadata"])
        self.assertAlmostEqual(out["temperature_K"][4], 301.12081748)
        for bad in (dict(position_m=0.), dict(times_s=[1.]), dict(loss_per_s=-1.),
                    dict(image_pairs=True), dict(initial_modes_K=[[1.]])):
            with self.assertRaises(ValueError):
                os_physics.solve(dict(data, **bad))

    def test_clock_gaps_and_images(self):
        t = np.array([0, 1, 11, 70, 71, 204, 450])/100
        a = 300+np.cos(12*t)
        args = (t, a, 1., .2, 1., .09, 300., 302., [.5, -.12], .1, .1, 8)
        exact = solve(*args)
        grid = solve(*args, clock_Hz=100)
        for key in exact:
            np.testing.assert_allclose(grid[key], exact[key], rtol=0., atol=2e-12)
        for clock in (1, 0, True, 100.):
            with self.assertRaises(ValueError):
                solve(*args, clock_Hz=clock)

    def test_room_driven_uniform_ramp(self):
        # T=300+2t throughout. Ambient supplies 2 K/s and the boundary
        # follows T. Start the lagged sensor on its steady ramp.
        t = np.array([0., .02, .11, .4, 1., 2.])
        expected = 300+2*t
        for count in (2, 128):
            for clock in (None, 100):
                out = solve(t, expected, 1., .4, 1., .5, expected+4, 300.,
                            image_pairs=16, ambient_modes=count, clock_Hz=clock,
                            thermometer=dict(lag_s=.2, initial_K=299.6, modes=128))
                sensor = out["thermometer"]
                for data, key, exact, radius in (
                        (out, "temperature_K", expected, "radius_K"),
                        (sensor, "indicated_K", expected-.4, "radius_K"),
                        (sensor, "interval_mean_K", 299.6+t[1:]+t[:-1], "interval_radius_K")):
                    self.assertTrue(np.all(abs(data[key]-exact) <= np.array(data[radius])+1e-12))
                if count == 128:
                    self.assertLess(max(out["ambient_truncation_K"]), 5e-6)

    def test_ambient_zero_coupling_and_input(self):
        t = [0., .2, .5]
        def run(room, n=16):
            return solve(t, [300.]*3, 1., .4, 1., 0., room, 300., ambient_modes=n)
        self.assertEqual(run([300., 200., 400.])["temperature_K"], [300.]*3)
        for room in ([300.], [1., np.nan, 2.], [[300.]*3]):
            with self.assertRaises(ValueError):
                run(room)
        with self.assertRaises(ValueError):
            run([300.]*3, 0)

    def test_room_envelope_against_all_knot_signs(self):
        from itertools import product
        error = np.array([.8, .2, .1, 0.])
        def run(room, bound=0., count=256):
            return solve([0., .2, 1., 4.], [300.]*4, 1., .75, 1., .7, room, 300.,
                         thermometer=dict(lag_s=.25, initial_K=300., modes=256),
                         ambient_modes=count, ambient_error_K=bound, image_pairs=16)
        for count in (1, 64):
            centre = run(300., error, count)
            self.assertEqual(centre["ambient_radius_K"][0], 0.)
            for signs in product((-1., 1.), repeat=4):
                check = run(300+error*signs)
                for x, y, value, radius in (
                        (centre, check, "temperature_K", "ambient_radius_K"),
                        (centre["thermometer"], check["thermometer"], "indicated_K", "ambient_radius_K"),
                        (centre["thermometer"], check["thermometer"], "interval_mean_K",
                         "ambient_interval_radius_K")):
                    # Allow for the separate high-resolution reference's own tail.
                    ref = y[radius.removeprefix("ambient_")]
                    self.assertTrue(np.all(abs(np.subtract(x[value], y[value]))
                                           <= np.add(x[radius], ref)+1e-12))
        for bad in (-1., [0.], np.inf):
            with self.assertRaises(ValueError):
                run(300., bad)

    def test_room_error_from_first_instant(self):
        out = solve([0., 10.], [300., 300.], 1., .5, 1., 1., 300., 300.,
                    ambient_error_K=.2, image_pairs=24)
        steady = .2*(1-np.cosh(.5)/np.cosh(1.))
        self.assertAlmostEqual(out["ambient_radius_K"][-1], steady, places=6)
        self.assertEqual(out["temperature_K"], [300., 300.])
