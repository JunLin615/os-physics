import unittest

import numpy as np

from benchmarks.gradient_noise import case
from os_physics.identify import solve


class ThermometryFit(unittest.TestCase):
    def test_power_gradient_covariance(self):
        for mode in ("shared", "independent"):
            data = case(4, mode)
            result = solve(**data)
            self.assertEqual(result["rank"], 4)
            readings = dict(zip(result["parameters"], result["estimates"]))
            dt = readings["upper"]-readings["lower"]
            # k = -P * (2 dz)/(area * dT) - 0.08*(Tmid-300)
            ratio = .005/1e-4
            power = result["training"][0]["value"]
            variance = (.002*ratio/dt)**2 + .08**2*(.1**2+.02**2)
            variance += 2*(power*ratio/dt**2)**2*(.02**2+(.1**2 if mode == "independent" else 0.))
            self.assertAlmostEqual(result["std"][0]**2, variance, places=8)
            self.assertAlmostEqual(result["holdout"][0]["prediction_std"]**2, .002**2+.01*variance)

    def test_steady_and_transient_thermometry(self):
        steady = dict(kind="thermal", power_W=[0., 0.], links=[[0, 1, 2.]], fixed_K={"0": 290.})
        run = dict(name="bath", model=steady, bindings={"fixed_K/0": "bath"}, holdout=False,
                   observations=[dict(path="temperature_K/1", value=310., sigma=.05)])
        fit = solve("synthetic", dict(bath=290.), [run])
        self.assertAlmostEqual(fit["estimates"][0], 310.)
        self.assertAlmostEqual(fit["std"][0], .05)
        model = case()["experiments"][0]["model"]
        model.update(times_s=[0., 1.], initial_K=[300.]*len(model["fixed_K"]), capacity_J_m3K=[2e6])
        model["fixed_K"] = {i: [300., 300.] for i in model["fixed_K"]}
        run.update(model=model, bindings={"fixed_K/0/1": "bath"},
                   observations=[dict(path="history_K/1/0", value=310., sigma=.05)])
        fit = solve("synthetic", dict(bath=300.), [run])
        self.assertAlmostEqual(fit["estimates"][0], 310.)
        for key in ("fixed_K/0", "fixed_K/0/0"):
            with self.assertRaisesRegex(ValueError, "invalid binding"):
                solve("synthetic", dict(bath=300.), [dict(run, bindings={key: "bath"})])
