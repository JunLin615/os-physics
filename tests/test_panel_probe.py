import unittest

import numpy as np
import mpmath as mp

from benchmarks.panel_alarm import case
from benchmarks.panel_strip import thermometer
from os_physics._panel_history import _probe
from os_physics.project import run


class PanelProbe(unittest.TestCase):
    def test_equal_poles_and_slow_readout(self):
        for r in (0., 1., 15.):
            for tau in (1., 1e8):
                # State: derivative, surface rise, probe rise, integrated probe.
                A = [[-r, 0, 0, 0], [1, 0, 0, 0], [0, 1/tau, -1/tau, 0], [0, 0, 1, 0]]
                with mp.workdps(40):
                    _, _, end, integral = map(float, mp.expm(mp.matrix(A)) * mp.matrix([3, 2, -1, 0]))
                mean = 2+3*((r+np.expm1(-r))/r**2 if r else .5)
                row = _probe(np.array([r]), np.array([3.]), 2., -1., 1., tau, mean, None)
                self.assertAlmostEqual(row["end_K"], end, places=12)
                self.assertAlmostEqual(row["mean_K"], integral, places=12)

    def test_registered_bath(self):
        data = case(2, True)
        data["pulse"].update(surface_h_W_m2K=1000., probe_tau_s=.005,
                             sensor=thermometer((.55, .95)))
        result = run(data, "import_loads")
        self.assertAlmostEqual(result["result"]["thermal_baths"][0]["area_m2"], 1e-4)
        for row in result["continuous"].values():
            a, b = row["observation"]
            self.assertEqual(a["probe"]["end_K"], b["probe"]["start_K"])
            self.assertLess(a["probe"]["end_K"], a["end_K"])
            self.assertGreater(b["probe"]["mean_K"], b["mean_K"])
            self.assertLess(a["probe"]["alarm"]["duration_s"][1], a["alarm"]["duration_s"][0])
        # Split each constant forcing into two intervals without changing physics.
        data["pulse"].update(times_s=[0., .05, .1, .15, .2], power_scale=dict(joint=[1, 1, 0, 0]))
        split = run(data, "import_loads")
        for k, series in result["continuous"].items():
            for i, obs in enumerate(series["observation"]):
                a, b = split["continuous"][k]["observation"][2*i:2*i+2]
                self.assertAlmostEqual(obs["probe"]["end_K"], b["probe"]["end_K"])
                self.assertAlmostEqual(obs["probe"]["mean_K"],
                                       (a["probe"]["mean_K"]+b["probe"]["mean_K"])/2)

    def test_validation(self):
        for spec in (dict(surface_h_W_m2K=-1), dict(probe_tau_s=0),
                     dict(probe_tau_s=1, compare_capacity=False, alarm=None)):
            data = case(1, False)
            data["pulse"].update(spec)
            with self.assertRaises(ValueError):
                run(data, "import_loads")
