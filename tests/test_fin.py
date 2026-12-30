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
