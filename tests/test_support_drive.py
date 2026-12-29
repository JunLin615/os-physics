import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class SupportDrive(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("examples/support_drive.json").read_text())

    def test_rigid_rotation_and_common_motion(self):
        static, common, phased = solve(self.case)["samples"]
        np.testing.assert_allclose(static["displacement_real_m"][0], [-1e-6, 0, 0])
        np.testing.assert_allclose(static["reaction_real_N"], 0, atol=1e-14)
        w = 20*np.pi
        s = 1 + 1j*w*0.0002
        z = 1e-6*(1 + 50*w*w/(240000*s - 20*w*w))
        self.assertAlmostEqual(common["displacement_real_m"][0][2], z.real, 16)
        self.assertAlmostEqual(common["displacement_imag_m"][0][2], z.imag, 16)
        x = (1-1j)*1e-6*80000*s/(80000*s - 20*w*w)
        self.assertAlmostEqual(phased["displacement_real_m"][0][0], x.real, 16)
        self.assertAlmostEqual(phased["displacement_imag_m"][0][0], x.imag, 16)
        self.assertLess(phased["support_power_W"][5], 0)
        self.assertGreater(phased["input_W"], 0)
        self.assertLess(abs(phased["imbalance_W"]), 1e-17)
        self.assertLess(phased["max_residual_N"], 1e-12)

    def test_lossless_exchange(self):
        self.case["stiffness_s"] = 0
        row = solve(self.case)["samples"][-1]
        self.assertGreater(max(row["support_power_W"]), 1e-6)
        self.assertLess(abs(row["input_W"]), 1e-17)
        self.case["drive_Hz"][2] = np.sqrt(4000)/(2*np.pi)
        with self.assertRaisesRegex(ValueError, "resonance|singular"):
            solve(self.case)

    def test_modal_audit(self):
        with self.assertRaisesRegex(ValueError, "repeated"):
            solve(dict(self.case, audit_modes=1))
        shear = solve(dict(self.case, audit_modes=2))["samples"][1]["audit"]
        np.testing.assert_allclose(shear["drive_minus_natural_Hz"],
                                   [10-np.sqrt(4000)/(2*np.pi)]*2)
        self.assertGreater(shear["max_error_m"], 1e-6)
        self.assertEqual(shear["observed_error_m"][1], [0, 0, 0])
        static = solve(dict(self.case, audit_modes=2))["samples"][0]["audit"]
        self.assertLess(static["max_error_m"], 1e-18)
        full = solve(dict(self.case, audit_modes=3))["samples"]
        self.assertLess(max(s["audit"]["max_error_m"] for s in full), 1e-16)

    def test_sparse_audit_replay(self):
        from benchmarks.shutter import drive
        from os_physics.project import record, replay
        case = dict(drive(1, 1200), audit_modes=4)
        data = record(case, source="synthetic", revision="test", readings={
            "samples/0/audit/natural_Hz/0": dict(unit="Hz", absolute=0),
            "samples/0/audit/max_error_m": dict(unit="m", absolute=0)})
        self.assertTrue(replay(data)["within"])

    def test_input(self):
        for key, value in (("observe", [1, 1]), ("stiffness_s", -1),
                           ("prescribed_imag_m", []), ("drive_Hz", [-1])):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                solve(dict(self.case, **{key: value}))
