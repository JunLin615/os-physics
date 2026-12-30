from fractions import Fraction as F
import unittest

from benchmarks.panel_variable_windows import synthetic
from os_physics.probe_step import cover_shift, shifted, solve


class StepRate(unittest.TestCase):
    def test_negative_start_and_clock_width(self):
        r = synthetic()
        start, width = shifted(r, F(-1, 16), F(1, 32), (F(1, 2), F(2)))["windows_s"][0]
        t = F(-.0005)
        self.assertLessEqual(start[0], 2*t-F(1, 16))
        self.assertGreaterEqual(start[1], t/2+F(1, 32))
        self.assertEqual(width, [.0005, .002])

    def test_scale_symmetry_and_incorrect_duration(self):
        r = synthetic()
        args = dict(mean_s=.006, spread_s=.002, weight=.75, shifts=[0, 0], rates=[2, 2])
        result = solve(dict(operation="cover_shift", record=r, options=args))
        self.assertTrue(result["feasible_witness"])
        self.assertEqual(result["retained"][0]["rate"], ["2", "2"])
        for _, width in r["windows_s"]:
            width[:] = [t/2 for t in width]
        self.assertTrue(cover_shift(r, **args)["excluded"])

    def test_common_rate_point_and_invalid_scale(self):
        r = synthetic()
        result = cover_shift(r, .003, .001, .75, shifts=[0, 0], rates=[.5, 1.5], levels=0)
        self.assertEqual([p["rate"] for p in result["retained"][0]["points"]], ["1"])
        with self.assertRaises(ValueError):
            cover_shift(r, .003, .001, .75, rates=[0., 1.])

    def test_replay_shifted_windows_in_binary_floats(self):
        import math
        r = synthetic()
        rate, shift = 1.0328125, .00001875
        result = cover_shift(r, .0031, .001, .75, shifts=[shift]*2, rates=[rate]*2)
        witness = result["retained"][0]["uniform"]
        gain, baseline = (float(F(witness[k])) for k in ("amplitude_K", "baseline_K"))
        for ((t, _), (h, _)), y in zip(r["windows_s"], r["samples_K"], strict=True):
            a, width = t*rate+shift, h*rate
            def value(tau):
                if not width:
                    return 1-math.exp(-max(a, 0.)/tau)
                u, v = max(a, 0.), max(a+width, 0.)
                return (v-u+tau*(math.exp(-v/tau)-math.exp(-u/tau)))/width
            measured = baseline+gain*(.75*value(.0026)+.25*value(.0046))
            self.assertLess(abs(measured-y), r["error_K"])
