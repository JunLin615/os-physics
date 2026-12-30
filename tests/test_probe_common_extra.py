from fractions import Fraction as F
import unittest

from benchmarks.probe_common_extra import responses, study
from benchmarks.probe_lag_box import request


class ExtraClock(unittest.TestCase):
    def replay(self, out):
        self.assertEqual(out["status"], "ambiguous")
        case = request()
        for scale, fit in zip(out["lag_boxes"], out["witnesses"], strict=True):
            t, rate = F(fit["shift_s"]), F(fit["rate"])
            g, z = F(fit["gain_change"]), F(fit["zero_change_K"])
            self.assertLessEqual(abs(t), F(out["shift_s"]))
            self.assertLessEqual(abs(rate-1)*10**6, F(out["rate_ppm"]))
            self.assertLessEqual(abs(g)*10**6, F(out["gain_ppm"]))
            self.assertLessEqual(abs(z), F(out["zero_K"]))
            runs = responses(case, scale, [t]*2, [rate]*2)
            for label, (record, shapes) in zip(("rise", "pulse"), runs, strict=True):
                x, y = map(F, fit[label])
                self.assertGreater(x, 0)
                for value, shape in zip(record["samples_K"], shapes):
                    for v in shape:
                        self.assertLessEqual(abs(x*F(v)+y-F(value)), F(record["error_K"]))
                if label == "pulse":
                    for v in shapes[-1]:
                        prediction = x*(1+g)*F(v)+y+z
                        self.assertLessEqual(abs(prediction-F(out["reading_K"])), F(out["error_K"]))

    def test_shift(self):
        self.assertEqual(study(shift_s=1e-9)["status"], "separated")
        self.replay(study(shift_s=3e-9))

    def test_rate_and_drift(self):
        self.replay(study(rate_ppm=.2))
        self.replay(study(gain_ppm=1., zero_K=.5e-6))
        self.assertEqual(study(gain_ppm=1.)["status"], "separated")
        with self.assertRaises(ValueError):
            study(gain_ppm=1e6)

    def test_continuous_path_bands(self):
        out = study(fast_ppm=.01, slow_ppm=.01, shift_s=1e-9, rate_ppm=.02,
                    gain_ppm=.1, zero_K=1e-8)
        self.assertEqual(out["status"], "separated")
        first, second = out["reading_bounds_K"]
        self.assertLess(first[1], second[0])
        for center, box in zip(out["scales"], out["lag_boxes"]):
            for c, (a, b) in zip((1., center), box):
                self.assertLessEqual(F(a), F(c)-F(.01)/10**6)
                self.assertGreaterEqual(F(b), F(c)+F(.01)/10**6)
        with self.assertRaises(ValueError):
            study(rate_cells=0)
        self.replay(study(fast_ppm=.01, slow_ppm=.01, shift_s=4e-9))
