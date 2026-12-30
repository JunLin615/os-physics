import unittest

import numpy as np

from benchmarks.import_loads import pulse
from os_physics._panel_history import _coverage, _area_weights
from os_physics.project import run


class Alarm(unittest.TestCase):
    def test_nonmonotone(self):
        # T=300+exp(-t)-exp(-2t), roots at exp(-t) = .8 and .2.
        args = (np.array([1., 2.]), np.array([-1., 2.]), 300., 3., 300.16, 1e-8)
        row = _coverage(*args, allowance_K=1e-10)
        lo, hi = row["duration_s"]
        self.assertLess(lo, np.log(4))
        self.assertGreater(hi, np.log(4))
        self.assertLess(hi-lo, 1e-7)
        self.assertEqual(_coverage(*args, max_panels=1)["duration_s"], [0., 3.])
        self.assertEqual(_coverage(*args, allowance_K=2., max_panels=5)["panels"], 5)

    def test_area(self):
        x = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., -3., 0.]])
        w = _area_weights(x, [[0, 1, 2], [1, 0, 3]])
        np.testing.assert_allclose(w, np.array([4, 4, 1, 3])/12)
        self.assertAlmostEqual(w @ x[:, 1], -2/3)

    def test_rebuilt(self):
        for steps in (1, 4):
            ref = run(pulse(steps), "import_loads")["continuous"]
            for name, target in (("lumped", 0.), ("consistent", .145144662)):
                obs = ref[name]["observation"]
                lo, hi = np.sum([r["alarm"]["duration_s"] for r in obs], axis=0)
                self.assertLessEqual(lo, target)
                self.assertGreaterEqual(hi, target)
                self.assertLess(hi-lo, 1e-8)
                for row, field in zip(obs, ref[name]["interval_mean_K"]):
                    self.assertAlmostEqual(row["mean_K"], np.mean(np.array(field)[[1,3,7,1,7,5]]))

    def test_settings(self):
        for k, v in (("threshold_K", 0.), ("resolution_s", 0.), ("max_panels", True),
                     ("allowance_K", -1.)):
            data = pulse(1)
            data["pulse"]["alarm"][k] = v
            with self.assertRaises(ValueError):
                run(data, "import_loads")

    def test_odd_heating(self):
        from benchmarks.panel_alarm import compare
        original = compare(2, False)
        mirrored = compare(2, True)
        for name in ("lumped", "consistent"):
            self.assertGreater(original[name]["hot_s"][0], .12)
            self.assertEqual(mirrored[name]["hot_s"], [0., 0.])
            self.assertAlmostEqual(mirrored[name]["end_rise_K"], 0.)
            self.assertGreater(mirrored[name]["local_span_K"], .8)
