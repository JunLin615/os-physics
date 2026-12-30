import unittest

import numpy as np

from benchmarks.base_probe_wave_drag import modes, request
from benchmarks.base_probe_wave_offset import study, traces
from os_physics.project import run


class Offset(unittest.TestCase):
    def test_shift_curve_and_native_witness(self):
        coarse, allowance, tail = traces(5, 1, np.array([0., 20.e-6]))
        fine, _, _ = traces(5, 1, np.array([0., 10.e-6, 20.e-6]))
        gap = np.linalg.norm(coarse.mean(axis=1)-fine[:, 1], axis=-1)
        self.assertGreater(gap.max(), .0001)
        self.assertLess(gap.max(), allowance[0]+2*tail)
        d = request(5, 1)
        for item in d["relative_probes"].values():
            item["windows_s"] = (np.array(item["windows_s"])+20.e-6).tolist()
            item["point_m"] = [.12, .0, .0]
        history = run(d, "base_history")["relative_probes"]
        expected = np.array([history[axis]["candidates"][0]["predicted_m"] for axis in "xyz"]).T
        np.testing.assert_allclose(coarse[0, 1], (expected-modes()[0])*1.e9, rtol=0., atol=1.e-6)

    def test_scaled_time_matches_direct_and_native(self):
        from benchmarks.base_probe_wave_drag import EDGES
        offsets = np.array([-20.e-6, 20.e-6])
        coarse, allowance, tail = traces(5, 1, offsets, True)
        nominal, _, _ = traces(5, 1, np.array([0.]))
        gap = np.linalg.norm(coarse.mean(axis=1)-nominal[:, 0], axis=-1)
        self.assertLess(gap.max(), allowance[0]+2*tail)
        d = request(5, 1)
        for item in d["relative_probes"].values():
            item["windows_s"] = (np.array(item["windows_s"])*(1+offsets[0]/EDGES[-1])).tolist()
            item["point_m"] = [.12, 0., 0.]
        history = run(d, "base_history")["relative_probes"]
        expected = np.array([history[axis]["candidates"][0]["predicted_m"] for axis in "xyz"]).T
        np.testing.assert_allclose(coarse[0, 0], (expected-modes()[0])*1.e9, rtol=0., atol=1.e-6)

    def test_exclusion_and_domain(self):
        result = study(6, cells=2)
        self.assertGreater(result["minimum_peak_nm"][0], 10.)
        self.assertLessEqual(np.linalg.norm(result["witness_errors_nm"], axis=-1).max(),
                             result["minimum_peak_nm"][1])
        for opts in (dict(cells=0), dict(delay_us=251), dict(y_mm=50.)):
            with self.assertRaises(ValueError):
                study(**opts)

    def test_affine_chord_and_native_replay(self):
        from benchmarks.base_probe_wave_offset import affine
        from benchmarks.base_probe_wave_audit import joint
        from benchmarks.base_probe_crossmesh import replay

        values, radii, tail = affine(
            4, 2, np.array([0., 0., 20.e-6, 20.e-6, 10.e-6]),
            np.array([-.005, .005, -.005, .005, 0.]), [np.arange(4)], "x")
        gap = np.linalg.norm(values[:, :4].mean(1)-values[:, 4], axis=-1)
        self.assertGreater(gap.max(), .0001)
        self.assertLess(gap.max(), radii[0]+2*tail)
        result = joint([(4, 2, "x")], cells=1, divisions=1, rate_ppm=1500.)
        np.testing.assert_allclose(replay(result), result["witness_peaks_nm"], atol=1.e-6, rtol=0.)
        with self.assertRaises(ValueError):
            joint([(4, 2, "x")], rate_ppm=-1.)
