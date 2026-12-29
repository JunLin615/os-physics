import math
from unittest import TestCase

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.probe_window import model
from os_physics import solve
from os_physics.thermometer import readout


class ProbeWindow(TestCase):
    def test_ramp(self):
        for tau in (0., .25, 2., 1e5):
            result = readout([0, 1], [300, 302], source="ramp",
                             tau_s=tau, windows_s=[[0, 1]])
            loss = -math.expm1(-1/tau) if tau else 1.
            self.assertAlmostEqual(result["history_K"][-1], 302-2*tau*loss)
            expected = 300+1/(3*tau) if tau > 1e4 else 301-2*tau*(1-tau*loss)
            self.assertAlmostEqual(result["windows"][0]["mean_K"], expected)

    def test_overlapping_windows(self):
        t = [0., .7, 2., 3.]
        temp = [300., 310., 302., 303.]
        windows = [[1.4, 2.9], [.1, 1.5], [.7, 2.], [.15, .27]]
        result = readout(t, temp, source="pulse", tau_s=.45, initial_K=304., windows_s=windows)
        ref = solve_ivp(lambda s, y: [(np.interp(s, t, temp)-y[0])/.45, y[0]],
                        (0., 3.), [304., 0.], dense_output=True, max_step=.01,
                        rtol=1e-12, atol=1e-12)
        for (a, b), row in zip(windows, result["windows"]):
            self.assertAlmostEqual(row["mean_K"], (ref.sol(b)[1]-ref.sol(a)[1])/(b-a), places=6)

    def test_preserve_surface(self):
        r = solve(model(1, 4))["fields"]["thermometers"]
        self.assertEqual(r["offset"]["history_K"], r["slow"]["history_K"])
        self.assertEqual(r["ideal"]["readout"]["history_K"], r["offset"]["history_K"])
        self.assertLess(r["slow"]["readout"]["history_K"][4], r["offset"]["history_K"][4])

    def test_invalid(self):
        for spec in (dict(initial_K=300), dict(tau_s=-1), dict(source=""),
                     dict(windows_s=[[0, 2]]), dict(windows_s=[[1, 1]])):
            with self.assertRaises(ValueError):
                readout([0, 1], [300, 302],
                        **(dict(source="test", tau_s=0., windows_s=[[0, 1]]) | spec))
