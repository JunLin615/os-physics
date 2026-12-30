from fractions import Fraction as F
import unittest

from benchmarks.probe_extra_jitter import study
from benchmarks.probe_lag_box import request
from os_physics.probe_step import fit_windows


class UnknownTrigger(unittest.TestCase):
    def test_common_reading(self):
        self.assertTrue(study(3e-9)["separated"])
        out = study(5e-9)
        self.assertFalse(out["separated"])
        for scale, point in zip(out["slow_scales"], out["witnesses"], strict=True):
            t = point["start_s"]
            self.assertLessEqual(abs(F(t)-F(out["start_s"])), F(out["jitter_s"]))
            run, = request()["options"]["companions"]
            record = run["record"]
            record["windows_s"].append([[t, t], [out["width_s"]]*2])
            record["samples_K"].append(float(F(out["reading_K"])))
            shapes = fit_windows(**run, mean_s=.003, spread_s=.001, weight=.75,
                                 lag_scales=[[1., 1.], [scale, scale]])["responses"]
            targets = record["samples_K"][:-1]+[F(out["reading_K"])]
            for i, (row, y) in enumerate(zip(shapes, targets, strict=True)):
                tol = record["error_K"] if i < 7 else out["error_K"]
                for z in row:
                    pred = F(point["amplitude_K"])*F(z)+F(point["baseline_K"])
                    self.assertLessEqual(abs(pred-F(y)), F(tol))

    def test_looser_existing_meter(self):
        self.assertIn("witnesses", study(0., .0001))
        with self.assertRaises(ValueError):
            study(-1.)

    def test_after_fall(self):
        self.assertTrue(study(3.6e-9)["separated"])
        self.assertIn("witnesses", study(3.7e-9))
        run, = request()["options"]["companions"]
        record = run["record"]
        record["windows_s"][-1] = [[.018, .020], [0., .0005]]
        def read():
            return fit_windows(**run, mean_s=.003, spread_s=.001, weight=.75)["responses"][-1]
        low, high = read()
        for t, h, endpoint in ((.018, 0., 1), (.020, .0005, 0)):
            record["windows_s"][-1] = [[t, t], [h, h]]
            self.assertEqual(read()[endpoint], (low, high)[endpoint])
