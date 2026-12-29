import unittest

import numpy as np

from benchmarks.base_band import experiment
from benchmarks.solid_sampling import request
from os_physics.solid_gauges import _offset_range, _samples, solve, base_gauges


class TriggerOffsets(unittest.TestCase):
    def test_turn(self):
        # y'=1-2 exp(-t), so y reaches its minimum at log(2).
        record = dict(times_s=[0., 2.], strain=[0., 2.],
                      readout=dict(tau_s=1., initial_strain=1.))
        result = _offset_range(record, np.array([.5]), [-.5, 1.5])
        self.assertAlmostEqual(result["min"]["offset_s"], np.log(2)-.5)
        self.assertAlmostEqual(result["min"]["indicated_strain"], np.log(2))
        self.assertEqual(result["max"]["offset_s"], 1.5)

    def test_common_shift(self):
        record = dict(times_s=[0., 1., 2.], strain=[0., 1., 0.])
        result = _offset_range(record, np.array([.5, 1.5]), [-.5, .5])
        self.assertEqual(result["max"]["indicated_strain"], .5)
        self.assertEqual(result["min"]["indicated_strain"], .5)

    def test_filtered_pair(self):
        case = experiment(32,.001,.012,3)
        for gauge in case["gauges"].values():
            gauge["sample_offset_s"] = [-.009,.014]
        result = base_gauges(**case)
        pair = result["pairs"]["diagonal"]["sampled"]
        interval = pair["independent_offset_range"]
        self.assertLess(interval["min"], pair["indicated_strain"])
        self.assertGreater(interval["max"], pair["indicated_strain"])
        for gauge in result["gauges"].values():
            samples = gauge["samples"]
            grid = np.asarray(samples["times_s"])
            shifts = np.linspace(-.009,.014,2001)
            dense = _samples(gauge, (grid+shifts[:, None]).ravel())
            means = np.asarray(dense["indicated_strain"]).reshape(-1,3).mean(axis=1)
            for key, target in (("min", means.min()), ("max", means.max())):
                witness = samples["offset_range"][key]
                self.assertAlmostEqual(witness["indicated_strain"], target, delta=1e-10)
                replay = _samples(gauge, grid+witness["offset_s"])
                self.assertAlmostEqual(replay["mean_indicated_strain"],
                                       witness["indicated_strain"], places=14)

    def test_invalid_and_fixed_reference(self):
        case = request()
        gauge = case["gauges"]["top"]
        for invalid in ([.01,.02], [0.,.1], [-.1,0.], [0], [0.,np.nan]):
            gauge["sample_offset_s"] = invalid
            with self.assertRaisesRegex(ValueError, "sample_offset_s"):
                solve(**case)
        gauge["sample_offset_s"] = [0.,0.]
        pair = solve(**case)["pairs"]["height"]["sampled"]
        self.assertEqual(pair["independent_offset_range"]["min"], pair["indicated_strain"])
        del gauge["sample_times_s"]
        with self.assertRaisesRegex(ValueError, "sample_times_s"):
            solve(**case)
