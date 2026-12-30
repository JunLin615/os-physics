import unittest

import numpy as np

from benchmarks.base_probe_wave_space import axial, split


class AxialRestriction(unittest.TestCase):
    def test_rigid_acceleration_includes_root(self):
        k, m, force, _ = axial(4)
        self.assertAlmostEqual(-force[0], .6)
        self.assertAlmostEqual(m[0].sum(), .5)
        self.assertAlmostEqual(np.linalg.solve(k, force)[-1], -.005**2/2)

    def test_signed_section_terms(self):
        for mirror in ("", "yz"):
            row = split(6, 2, mirror)
            total = np.sum([row[key] for key in ("line_minus_echo_m", "mean_minus_line_m",
                                                  "local_minus_mean_m")], axis=0)
            np.testing.assert_allclose(total, row["local_minus_echo_m"], atol=1e-20)
            if not mirror:
                self.assertAlmostEqual(total[2]*1e9, 70.190, delta=.001)
                self.assertAlmostEqual(row["local_minus_mean_m"][2]*1e9, 58.114, delta=.001)

    def test_inertia_terms_cancel_before_arrival(self):
        row = split(6, 2)
        terms = row["inertia"]
        self.assertLess(terms["interior_load_norm_kg"], 1e-13)
        self.assertGreater(terms["load_defect_norm_kg"], .02)
        self.assertLess(terms["load_m"][0], -16e-9)
        self.assertGreater(terms["relative_mass_m"][0], 16e-9)
        np.testing.assert_allclose(np.add(terms["load_m"], terms["relative_mass_m"]),
                                   np.subtract(row["local_minus_echo_m"], row["line_minus_echo_m"]),
                                   atol=1e-20)
