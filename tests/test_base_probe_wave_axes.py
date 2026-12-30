import unittest

import numpy as np

from benchmarks.base_probe_wave_axes import study, transfer
from benchmarks.base_probe_wave_drag import ACCEL, request
from os_physics.project import run


class Axes(unittest.TestCase):
    def test_reflect_whole_mesh_and_keep_probe_fixed(self):
        report = study(2, check=True)
        self.assertLess(np.max(np.abs(report["minus_history_m"])), 1e-16)
        self.assertGreater(np.max(report["parity_defect_m"]), 1e-10)
        self.assertGreater(np.max(abs(np.subtract(report["sensor_mean_error_m"],
                                                  report["mesh_mean_error_m"]))), 1e-10)

    def test_component_and_aligned_parity(self):
        report = study(3)
        data = request(3)
        data["base_m_s2"] = (ACCEL.T*[1., 0., 0.]).tolist()
        for probe in data["relative_probes"].values():
            probe["readout"]["initial_m"] = 0.
        result = run(data, "base_history")["relative_probes"]
        direct = np.array([result[a]["candidates"][0]["predicted_m"] for a in "xyz"]).T
        np.testing.assert_allclose(np.asarray(report["by_axis_m"])[:, :, 0], direct,
                                   atol=1e-16, rtol=0.)
        mirrored = study(3, mirror="yz")
        self.assertLess(np.max(mirrored["parity_defect_m"]), 1e-16)
        np.testing.assert_allclose(mirrored["mesh_mean_error_m"], mirrored["total_error_m"],
                                   atol=1e-16, rtol=0.)
        np.testing.assert_allclose(mirrored["sensor_mean_error_m"], mirrored["diagonal_error_m"],
                                   atol=1e-16, rtol=0.)
        with self.assertRaises(ValueError):
            transfer(np.array([140.**2]), .001)
