import unittest

import numpy as np

from os_physics import examples
from os_physics._base_stress import _preloaded_peak


class MountStress(unittest.TestCase):
    def test_uniaxial(self):
        xx = np.array([1., 0, 0, 0, 0, 0])
        peak, phase = _preloaded_peak(-7*xx, (3+4j)*xx, False)
        self.assertAlmostEqual(peak, 12.)
        self.assertAlmostEqual(phase, np.arctan2(4., -3.))
        self.assertEqual(_preloaded_peak(-7*xx, 3*xx, True), (4., 0.))
        self.assertEqual(_preloaded_peak(0*xx, 0*xx, False), (0., 0.))

    def test_independent_phase_scan(self):
        data = examples.solve("analysis/mount_harmonic")
        static = np.asarray(data["result"]["history"][1]["structure"]["stress_Pa"])
        for row in data["vibration"]["harmonic"]["responses"]:
            result = row["stress"]
            np.testing.assert_array_equal(static[[0, 6]], result["preload_Pa"])
            for s, a, b, peak, phase in zip(*(result[k] for k in (
                    "preload_Pa", "stress_real_Pa", "stress_imag_Pa",
                    "total_peak_Pa", "phase_rad")), strict=True):
                t = np.append(np.arange(8192)*np.pi/4096, phase)
                stress = s+np.outer(np.cos(t), a)-np.outer(np.sin(t), b)
                tensor = stress[:, [[0,3,5],[3,1,4],[5,4,2]]]
                dev = tensor-np.eye(3)*stress[:, :3].mean(axis=1)[:, None, None]
                vm = np.sqrt(1.5*np.sum(dev**2, axis=(1,2)))
                self.assertAlmostEqual(peak, vm[-1], places=8)
                self.assertGreaterEqual(peak+1e-9, vm[:-1].max())
                self.assertAlmostEqual(peak, vm[:-1].max(), delta=.0001)
