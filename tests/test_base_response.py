import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np

from os_physics.base_response import sweep

CASE = Path(__file__).resolve().parents[1] / "studies/base_sweep.json"


class BaseResponse(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(CASE.read_text())

    def test_rayleigh(self):
        r = sweep(**self.data)
        w = 2*np.pi*np.array(r["drive_Hz"])
        # The apex has free mass 20 kg and a base coupling of 50 kg.
        expected = -50/(240000 - 20*w*w + 1j*w*(2*20 + .0002*240000))
        full = r["direct"]
        tip = np.array(full["relative_real_m"]) + 1j*np.array(full["relative_imag_m"])
        acc = (np.array(full["absolute_accel_real_m_s2"])
               + 1j*np.array(full["absolute_accel_imag_m_s2"]))
        np.testing.assert_allclose(tip[:, 3, 2], expected)
        np.testing.assert_allclose(acc[:, 3, 2], 1-w*w*expected)
        np.testing.assert_allclose(acc[:, 0, 2], 1)
        low, all_modes = r["truncations"]
        np.testing.assert_allclose(low["retained_mass_kg"], [125, 125, 0])
        np.testing.assert_allclose(r["available_mass_kg"], [125]*3)
        np.testing.assert_allclose(low["max_error_m"], abs(expected))
        self.assertLess(max(all_modes["max_error_m"]), 1e-14)

    def test_coupled(self):
        s = self.data["structure"]
        s["nodes_m"].append([.2, .3, .1])
        s["tetrahedra"] = [[0,1,2,4], [0,1,3,4], [1,2,3,4], [0,2,3,4]]
        s["material_ids"] = [0]*4
        self.data["counts"] = [6]
        run = sweep(**self.data)["truncations"][0]
        self.assertLess(max(run["max_error_m"]), 1e-13)

    def test_cli(self):
        run = subprocess.run([sys.executable, "-m", "os_physics.base_response", str(CASE)],
                             capture_output=True, text=True, check=True)
        self.assertEqual(json.loads(run.stdout), sweep(**self.data))

    def test_rejections(self):
        for change in (dict(counts=[1]), dict(counts=[4]), dict(mass_per_s=-1),
                       dict(base_m_s2=[1]), dict(drive_Hz=[-1]), dict(source=""),
                       dict(counts=[2], mass_per_s=0, stiffness_s=0)):
            with self.assertRaises(ValueError):
                sweep(**dict(self.data, **change))
