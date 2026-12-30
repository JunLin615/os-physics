import unittest

import numpy as np

from benchmarks.base_probes import request
from os_physics.project import run


class SensorLag(unittest.TestCase):
    def test_three_equal_poles(self):
        data = request()
        del data["acceleration_logs"]
        w = np.sqrt(12000.)
        data.update(mass_per_s=2*w, base_m_s2=[[0., 0., 1.]]*2)
        probe = data["relative_probes"]["side"]
        initial = .000012
        probe.update(readout=dict(tau_s=1/w, initial_m=initial),
                     windows_s=[[.009, .03], [.002, .009], [.006, .021]])
        def evaluate():
            return run(data, "base_history")["relative_probes"]["side"]["candidates"][0]

        x = np.asarray(probe["windows_s"])*w
        # -2.5 modal drive times the 0.4 nodal interpolation weight.
        area = -(x+np.exp(-x)*(3+2*x+x*x/2))/w**2-initial*np.exp(-x)
        exact = (np.diff(area)/np.diff(x))[:, 0]
        result = evaluate()
        np.testing.assert_allclose(result["predicted_m"], exact, atol=1e-16, rtol=0.)
        data.update(times_s=[0., .005, .01, .06, .1], base_m_s2=[[0., 0., 1.]]*5)
        np.testing.assert_allclose(evaluate()["predicted_m"], exact, atol=1e-16, rtol=0.)
        del probe["readout"]
        np.testing.assert_allclose(result["unfiltered_m"], evaluate()["predicted_m"], atol=1e-16)

    def test_initial_state_and_gap(self):
        data = request()
        probe = data["relative_probes"]["side"]
        for invalid in ({}, {"tau_s": 0., "initial_m": 0.}, {"tau_s": .005, "initial_m": np.nan}):
            probe["readout"] = invalid
            with self.assertRaises(ValueError):
                run(data, "base_history")
        probe.update(readout=dict(tau_s=.005, initial_m=0.), windows_s=[[.028, .03]])
        late = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
        probe["windows_s"].insert(0, [.002, .009])
        both = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
        self.assertEqual(late["predicted_m"][0], both["predicted_m"][1])
