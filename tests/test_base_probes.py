import unittest

import numpy as np

from benchmarks.base_probes import request
from os_physics.project import run, record, replay


class RelativeProbes(unittest.TestCase):
    def test_ramp_window(self):
        data = request()
        del data["acceleration_logs"]
        data["base_m_s2"] = [[0., 0., 0.], [0., 0., .1]]
        probe = data["relative_probes"]["side"]
        del probe["log"]
        probe["windows_s"] = [[0., .1], [.023, .043], [.012, .032]]
        result = run(data, "base_history")
        out = result["relative_probes"]["side"]["candidates"][0]
        w = np.sqrt(12000.)
        times = np.asarray(probe["windows_s"])
        area = -2.5*.4*(times**2/2+np.cos(w*times)/w**2)/w**2
        np.testing.assert_allclose(out["predicted_m"], (np.diff(area)/np.diff(times))[:, 0],
                                   atol=1e-17, rtol=0.)
        self.assertEqual(len(result["times_s"]), 2)
        data["count"] = 2
        truncated = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
        np.testing.assert_allclose(truncated["predicted_m"], 0., atol=1e-17)

    def test_jumps_and_logs(self):
        data = request()
        def prediction(data):
            return run(data, "base_history")["relative_probes"]["side"]
        first = prediction(data)
        data["times_s"] = np.linspace(0., .1, 81).tolist()
        fine = prediction(data)
        row = first["candidates"][0]
        np.testing.assert_allclose(row["predicted_m"], fine["candidates"][0]["predicted_m"],
                                   atol=1e-16, rtol=0.)
        np.testing.assert_allclose(row["predicted_minus_log_m"],
                                   np.subtract(row["predicted_m"], first["log"]["readings_m"]))
        data = request()
        path = "relative_probes/side/candidates/0/predicted_minus_log_m/1"
        archive = record(data, analysis="base_history", source="synthetic", revision="test",
                         readings={path: dict(unit="m", absolute=1e-12)})
        self.assertTrue(replay(archive)["within"])
        archive["case"]["relative_probes"]["side"]["log"]["zero_raw"] = 1.
        self.assertFalse(replay(archive)["within"])

    def test_missing_and_tied(self):
        data = request()
        probe = data["relative_probes"]["side"]
        data["relative_probes"].update(missing=dict(probe, point_m=[2., 2., 2.]),
                                       vertex=dict(probe, point_m=[0., 0., 1.]))
        result = run(data, "base_history")["relative_probes"]
        self.assertEqual(result["missing"]["candidates"], [])
        self.assertEqual(result["missing"]["coverage"]["uncovered_indices"], [0])
        self.assertEqual(len(result["vertex"]["candidates"]), 3)
        for change in (dict(frame="sensor"), dict(axis=[0., 0., 2.]),
                       dict(windows_s=[[0., .11]]), dict(log=dict(probe["log"], max_gap_s=.001))):
            with self.assertRaises(ValueError):
                run(dict(data, relative_probes={"bad": dict(probe, **change)}), "base_history")
