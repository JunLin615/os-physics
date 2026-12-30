import unittest

import numpy as np

from benchmarks.base_probe_sample_curve import request
from os_physics.base_probe_vector import _sample_weights
from os_physics.project import run


class SampleCurve(unittest.TestCase):
    def test_independent_integration_and_break(self):
        data = request()
        result = run(data, "base_history")["density_groups"]["pair"]
        fit = result["retained"]
        weights = np.asarray(result["standard_weights"])
        np.testing.assert_allclose(weights.sum(0), 1.)
        self.assertGreaterEqual(weights.min(), 0.)
        self.assertGreater(fit["minimum_peak_m"][0], 23.e-9)
        self.assertLess(fit["minimum_peak_m"][1], 45.e-9)
        knots = np.array(data["density_groups"]["pair"]["sample_standards"]["indicated_m"])
        y = np.array(fit["fitted_reference_m"])
        for i, name in enumerate(result["probes"]):
            logs = data["relative_probes"][name]["end_logs"]
            means = []
            for endpoint in ("start", "end"):
                raw = logs[endpoint]["csv_text"].splitlines()[1:]
                values = [(20-int(row.split(",")[1]))*1.e-9 for row in raw]
                samples = np.interp(values, knots[:, i], y[:, i])
                means.extend((samples[:-1]+samples[1:])/2)
            np.testing.assert_allclose(np.array(fit["calibrated_m"])[:, i], means,
                                       rtol=0., atol=1.e-18)
        nominal = np.array(result["observed_ends_m"])[:, :, 0].ravel()
        naive = np.interp(nominal, knots[:, 0], y[:, 0])
        self.assertGreater(abs(naive-np.array(fit["calibrated_m"])[:, 0]).max(), 75.e-9)

    def test_partial_gates(self):
        probe = request()["relative_probes"]["z"]
        probe["windows_s"] = [[.25, 1.5]]
        for log in probe["end_logs"].values():
            log.update(csv_text="tick,raw\n0,0\n1,1\n2,2\n", seconds_per_tick=1.,
                       m_per_unit=1., zero_raw=0., max_gap_s=1.)
        weights = _sample_weights(probe, np.arange(3.))
        np.testing.assert_allclose(weights[:, 0], [.75**2/2/1.25, .675, .5**2/2/1.25])

    def test_out_of_range_sample_and_mixed_methods(self):
        data = request()
        group = data["density_groups"]["pair"]
        group["sample_standards"]["indicated_m"][0][0] = -90.e-6
        with self.assertRaisesRegex(ValueError, "sample"):
            run(data, "base_history")
        group["zero_radius_m"] = [0., 0.]
        with self.assertRaisesRegex(ValueError, "one calibration"):
            run(data, "base_history")
