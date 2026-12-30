import unittest

import numpy as np

from benchmarks.panel_bead import request
from benchmarks.panel_strip import thermometer
from os_physics.project import record, replay, run


class RegisteredWire(unittest.TestCase):
    def test_archive_and_balances(self):
        data = request(2, 1e4, .01, True, 1000., .002)
        key = "loaded/consistent/wire_history_K/1"
        project = record(data, analysis="import_loads", source="synthetic", revision="test",
                         readings={key: dict(unit="K", absolute=1e-10)})
        out = project["fields"]
        self.assertTrue(replay(project)["within"])
        self.assertEqual(len(out["case"]["thermal_baths"]), 2)
        plain = run(request(2, 1e4, .01, True, 1000.), "import_loads")
        self.assertEqual(out["continuous"], plain["continuous"])
        for name, path in out["loaded"].items():
            self.assertEqual(len(path["history_K"][0]), len(plain["loaded"][name]["history_K"][0]))
            self.assertEqual(path["wire_history_K"][0], 300.)
            for i, obs in enumerate(path["observation"]):
                self.assertAlmostEqual(path["history_K"][i+1][-1], obs["end_K"])
                self.assertAlmostEqual(obs["wire_bath_J"], .002*(path["wire_mean_K"][i]-300))
                self.assertLess(abs(obs["wire_residual_J"]), 1e-13)
                self.assertLess(abs(obs["residual_J"]), 1e-13)

    def test_rear_remains_when_front_masked(self):
        data = request(2, 1e4, .01, True, 3000., .002)
        data["pulse"]["sensor"] = thermometer((0., 1.))
        data["pulse"]["times_s"] = [0., 1., 5.]
        def history():
            return np.array(run(data, "import_loads")["loaded"]["consistent"]["history_K"])
        masked = history()
        data["pulse"].pop("surface_h_W_m2K")
        with self.assertRaisesRegex(ValueError, "shielding"):
            history()
        data["pulse"]["loaded_probe"]["exclude_bath"] = False
        np.testing.assert_allclose(masked, history(), atol=1e-10, rtol=0)
        data["pulse"].pop("sink")
        self.assertLess(np.ptp(masked[-1]), np.ptp(history()[-1])/2)

    def test_ambiguous_or_invalid(self):
        for key, value in (("group", "joint"), ("h_W_m2K", 0.), ("foo", 1)):
            data = request(2, 1e4, .01, True, 1000., .002)
            data["pulse"]["sink"][key] = value
            with self.assertRaisesRegex(ValueError, "sink"):
                run(data, "import_loads")
        with self.assertRaisesRegex(ValueError, "wire_J_K"):
            run(request(2, 1e4, 0., True, 1000., .002), "import_loads")
