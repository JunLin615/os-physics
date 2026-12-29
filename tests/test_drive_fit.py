import unittest

import numpy as np

from benchmarks.drive_fit import study, STIFFNESS, B, DELAY
from os_physics import solve
from os_physics.identify import solve as fit
from os_physics.study import read


class DriveFit(unittest.TestCase):
    def test_static_series(self):
        case = study(4)["experiments"][0]["model"]
        case.update(drive_Hz=[0.], prescribed_real_m=case["prescribed_real_m"][:1],
                    prescribed_imag_m=[[0.]*len(case["structure"]["fixed"])])
        result = solve(case)
        row = result["samples"][0]
        self.assertAlmostEqual(row["displacement_real_m"][0][0], 2e-6/3, 18)
        force = sum(row["reaction_real_N"][result["fixed"].index(i)]
                    for i in case["springs"][0]["dofs"])
        self.assertAlmostEqual(force, 1e4*2e-6/3, 14)

    def test_dynamic_ledger_and_delay(self):
        case = study(8)["experiments"][1]["model"]
        lagged = solve(case)["samples"]
        for i, sample in enumerate(lagged):
            self.assertGreater(sample["damping_W"], 0)
            self.assertLess(abs(sample["imbalance_W"]), 1e-18)
            self.assertLess(sample["max_residual_N"], 1e-12)
            for dof in case["delays"][0]["dofs"]:
                j = case["structure"]["fixed"].index(dof)
                u = .5e-6j*np.exp(-2j*np.pi*sample["frequency_Hz"]*DELAY)
                case["prescribed_real_m"][i][j] = float(u.real)
                case["prescribed_imag_m"][i][j] = float(u.imag)
        direct = solve(dict(case, delays=[]))["samples"]
        for a, b in zip(lagged, direct):
            for key in ("displacement_real_m", "displacement_imag_m"):
                np.testing.assert_allclose(a[key], b[key], atol=1e-18)

    def test_inverse_and_holdout(self):
        case = study(4)
        for run in case["experiments"]:
            y = solve(run["model"])
            for row in run["observations"]:
                row["value"] = read(y, row["path"])
        result = fit(**case)
        np.testing.assert_allclose(result["estimates"], [STIFFNESS, B, DELAY], rtol=1e-7)
        self.assertLess(result["holdout_chi_square"], 1e-12)
        weak = fit(**study(4, single=True))
        self.assertEqual(weak["rank"], 2)
        self.assertIsNone(weak["holdout_chi_square"])
        self.assertGreater(weak["holdout"][0]["unresolved_log_sensitivity"], 0)

    def test_bad_springs(self):
        case = study(4)["experiments"][0]["model"]
        for update in (dict(dofs=[0, 0]), dict(dofs=[3]), dict(stiffness_N_m=-1),
                       dict(weights=[1]*4)):
            with self.assertRaises(ValueError):
                solve(dict(case, springs=[dict(case["springs"][0], **update)]))

    def test_spring_modes(self):
        case = study(4)["experiments"][1]["model"]
        case["stiffness_s"] = .01
        full = solve(dict(case, audit_modes=16))["samples"]
        partial = solve(dict(case, audit_modes=2))["samples"]
        for a, b in zip(full, partial):
            self.assertLess(a["audit"]["max_error_m"], 1e-16)
            self.assertGreater(b["audit"]["max_error_m"], 1e-10)
            matrix = np.asarray(b["audit"]["modal_damping_per_s"])
            self.assertGreater(abs(matrix[0, 1]), 1.)
            np.testing.assert_allclose(matrix, matrix.T)
            self.assertGreater(np.linalg.eigvalsh(matrix).min(), 0.)
