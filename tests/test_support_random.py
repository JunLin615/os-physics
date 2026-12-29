import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class RandomSupport(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("examples/support_random.json").read_text())
        self.spec = self.case["cross_spectrum"]

    def test_common_rigid_base(self):
        self.case.pop("springs")
        self.spec["inputs"][1].pop("delay_s")
        self.spec.update(real_m2_Hz=[[[1e-14]*2]*2]*5, imag_m2_Hz=[[[0]*2]*2]*5)
        result = solve(self.case)
        w = 2*np.pi*np.array(self.spec["frequencies_Hz"])
        z = 1 + 50*w*w/(240000*(1+0.0002j*w) - 20*w*w)
        expected = np.sqrt(1e-14*np.dot([1, 2, 2, 2, 1], abs(z)**2))
        np.testing.assert_allclose(result["displacement_rms_m"][3][2], expected)
        self.assertLess(result["exposures"][0]["linear_rms_rad"], 1e-19)
        self.assertGreater(result["exposures"][1]["linear_rms_rad"], 1e-8)

    def test_independent_sources(self):
        self.case["springs"][0]["dofs"] = [2, 8]  # mix springs and direct constraints
        result = solve(self.case)
        self.case.pop("cross_spectrum")
        self.case.pop("exposure")
        self.case["observe"] = list(range(4))
        power = np.zeros(9)
        variance = np.zeros((4, 3))
        covariance = np.zeros((2, 2))
        left, right = [np.array(row["pattern"]) for row in self.spec["inputs"]]
        for f, weight in zip(self.spec["frequencies_Hz"], [1, 2, 2, 2, 1]):
            iw = 2j*np.pi*f
            delayed = right*np.exp(-iw*.003)
            for source in (left-.8j*delayed, .6*delayed):
                motion = 1e-7*np.sqrt(weight)*source
                row = solve(dict(self.case, drive_Hz=[f], prescribed_real_m=[motion.real.tolist()],
                                 prescribed_imag_m=[motion.imag.tolist()]))["samples"][0]
                power += 2*np.array(row["support_power_W"])
                z = np.array(row["displacement_real_m"])+1j*np.array(row["displacement_imag_m"])
                variance += abs(z)**2
                angle = (z[0, 2]-z[1, 2]*np.exp(iw*np.array([0, .012])))*np.expm1(iw*.005)/(iw*.005)
                covariance += np.outer(angle, angle.conj()).real
        np.testing.assert_allclose(result["support_power_W"], power, atol=1e-20)
        np.testing.assert_allclose(result["displacement_rms_m"], np.sqrt(variance), atol=1e-20)
        np.testing.assert_allclose(result["linear_covariance_rad2"], covariance)
        np.testing.assert_allclose(result["damping_W"], power.sum())
        self.assertLess(max(result["max_residual_N_m"]), 1e-6)

    def test_single_input(self):
        self.spec.update(inputs=self.spec["inputs"][:1], real_m2_Hz=[[[1e-14]]]*5,
                         imag_m2_Hz=[[[0]]]*5)
        result = solve(dict(self.case, exposure=None, observe=[3]))
        self.assertEqual(np.shape(result["transfer_real"]), (5, 1, 3, 1))
        np.testing.assert_allclose(result["input_W"], result["damping_W"])

    def test_invalid(self):
        with self.assertRaisesRegex(ValueError, "alone"):
            solve(dict(self.case, drive_Hz=[8]))
        with self.assertRaisesRegex(ValueError, "aligned"):
            solve(dict(self.case, observe=[1, 0]))
        self.spec["inputs"][0]["name"] = "right"
        with self.assertRaisesRegex(ValueError, "unique"):
            solve(self.case)

    def test_nested_grids(self):
        self.spec["frequencies_Hz"][1] = 9
        self.spec["real_m2_Hz"][1][0][0] *= 2
        result = solve(self.case)
        self.spec["subdivisions"] = 4
        refined = solve(self.case)
        levels = refined["quadrature"]
        self.assertEqual([level["samples"] for level in levels], [5, 9, 17])
        np.testing.assert_allclose(levels[0]["linear_covariance_rad2"], result["linear_covariance_rad2"])
        np.testing.assert_allclose(levels[2]["linear_covariance_rad2"], refined["linear_covariance_rad2"])
        self.spec.pop("subdivisions")
        for key in ("frequencies_Hz", "real_m2_Hz", "imag_m2_Hz"):
            data = np.array(self.spec[key])
            self.spec[key] = [item.tolist() for a, b in zip(data, data[1:])
                              for item in (a, (a+b)/2)] + [data[-1].tolist()]
        mid = solve(self.case)
        np.testing.assert_allclose(levels[1]["linear_covariance_rad2"], mid["linear_covariance_rad2"])
        for n in (True, 0, 3, -2, 1.5):
            self.spec["subdivisions"] = n
            with self.assertRaisesRegex(ValueError, "subdivisions"):
                solve(self.case)

    def test_correlated_stress_and_energy(self):
        self.spec["element_fields"] = True
        data = solve(self.case)
        fields = data["element_fields"]
        np.testing.assert_allclose(sum(fields["damping_W"]), data["damping_W"])
        # Independent prescribed affines on the unit tetrahedron at DC.
        # z0=0, z1=2, z2=-3 sets free apex x,y translation so shear vanishes.
        self.case.pop("springs")
        self.spec.update(inputs=[dict(name="tilt", pattern=[0, 0, 0, 1, 0, 2, 0, -1, -3])],
                         frequencies_Hz=[0, 2], real_m2_Hz=[[[1e-12]], [[0]]],
                         imag_m2_Hz=[[[0]], [[0]]])
        fields = solve(self.case)["element_fields"]
        # Deviatoric extension eps_x=-eps_y=1 microstrain. Normal stresses
        # are opposite in sign, their RMS values are equal.
        np.testing.assert_allclose(fields["stress_rms_Pa"], [[.96, .96, 0, 0, 0, 0]], atol=1e-14)
        np.testing.assert_allclose(fields["von_mises_rms_Pa"], [.96*np.sqrt(3)])
        np.testing.assert_allclose(fields["mean_strain_energy_J"], [.96e-6/6])
        self.assertEqual(fields["damping_W"], [0.])

    def test_fields_opt_in(self):
        self.assertNotIn("element_fields", solve(self.case))
        self.spec["element_fields"] = 1
        with self.assertRaisesRegex(ValueError, "element_fields"):
            solve(self.case)

    def test_graded_bed_field_energy(self):
        from benchmarks.random_stress import model
        case = model(1, .9)
        result = solve(case)
        fields = result["element_fields"]
        self.assertEqual(len(fields["stress_rms_Pa"]), len(case["structure"]["tetrahedra"]))
        np.testing.assert_allclose(sum(fields["damping_W"]), result["input_W"], rtol=1e-8)
        np.testing.assert_allclose(sum(fields["damping_W"]), result["damping_W"], rtol=1e-8)
