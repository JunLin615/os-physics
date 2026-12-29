import unittest

from benchmarks.section_bias import study
from benchmarks.weak_gradient import case
from os_physics.identify import solve


class ProfileTests(unittest.TestCase):
    def test_analytic_profile_and_holdout_exclusion(self):
        data = case()
        data["experiments"][1]["observations"][0]["value"] = -10.
        r = solve(**data)
        for row in r["profiles"]["k"]:
            k = row["value"]
            # Eliminate the common temperature and profile over the difference.
            expected = (.002*(k-4))**2/(.0002**2+2*(.001*k)**2)
            self.assertAlmostEqual(row["delta_chi_square"], expected)
            self.assertAlmostEqual(sum(row["estimates"][1:]), 600.2, places=6)
        self.assertLess(r["profiles"]["k"][-1]["delta_chi_square"], 2)
        self.assertGreater(r["holdout_chi_square"], 1)

    def test_no_nuisance_and_material_domain(self):
        data = study(4, "mean")
        r = solve(**data, profiles=dict(k=[.1, 4.]))
        bad, good = r["profiles"]["k"]
        self.assertEqual(bad["status"], "unresolved")
        self.assertIn("positive", bad["reason"])
        self.assertEqual(good["evaluations"], 1)
        self.assertAlmostEqual(good["delta_chi_square"], ((4-r["estimates"][0])/r["std"][0])**2)

    def test_invalid(self):
        for spec in ({}, {"other": [1.]}, {"k": []}, {"k": [0.]}, {"k": [True]}):
            with self.assertRaisesRegex(ValueError, "profiles"):
                solve(**dict(case(), profiles=spec))
