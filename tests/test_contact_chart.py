import unittest

import numpy as np

from os_physics import contact_chart, examples


class Chart(unittest.TestCase):
    def setUp(self):
        self.case = examples.load("analysis/contact_chart")

    def test_partition_and_restart(self):
        result = contact_chart.solve(**self.case)
        r = result["ledger"]
        for key, h, work, opened in (("common_old", 7, 2.5, .125), ("common_new", 7, 2.5, .125),
                                     ("removed_old", 9, 3.5, .375), ("added_new", 1, 0, .5)):
            self.assertAlmostEqual(r[key]["enthalpy_J"], h)
            self.assertAlmostEqual(r[key]["dissipated_J"], work)
            self.assertAlmostEqual(r[key]["open_m2"], opened)
        for field, exact in (("force_N", [1, 0, 5]), ("moment_Nm", [5/3, -10/3, -1/3])):
            np.testing.assert_allclose(np.add(r["common_old"][field], r["removed_old"][field]), exact)
        second = contact_chart.solve(result["reference"], self.case["rebuilt"], result["state"])
        self.assertEqual(set(second["ledger"]), {"common_old", "common_new"})
        new = second["ledger"]["common_new"]
        self.assertAlmostEqual(new["enthalpy_J"], 8)
        self.assertAlmostEqual(new["dissipated_J"], 2.5)
        for field in ("force_N", "moment_Nm"):
            np.testing.assert_allclose(new[field], r["common_new"][field])

    def test_change(self):
        self.case["rebuilt"]["pairs"] = ["other"]*2
        result = contact_chart.solve(**self.case)
        r = result["ledger"]
        self.assertEqual(r["changed_new"]["enthalpy_J"], 7)
        self.assertEqual(r["changed_old"]["dissipated_J"], 2.5)
        self.assertTrue(all(result["state"]["open"]))
        self.assertEqual(sum(result["state"]["dissipated_J_m2"]), 0)
        self.assertTrue(any(i["state"]["anchor_m"][0] for i in result["archive"]))

    def test_spin(self):
        old = self.case["reference"]
        self.case["rebuilt"] = dict(old, xyz_m=np.asarray(old["xyz_m"]) @
                                    np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]]))
        r = contact_chart.solve(**self.case)["ledger"]["common_new"]
        np.testing.assert_allclose(r["force_N"], [0, 1, 5], atol=1e-14)
        np.testing.assert_allclose(r["moment_Nm"], [10/3, 5/3, -1/3])

    def test_refuse(self):
        del self.case["added_enthalpy_J_m2"]
        with self.assertRaisesRegex(ValueError, "added_enthalpy"):
            contact_chart.solve(**self.case)
        self.case["state"]["open"][0] = True
        with self.assertRaisesRegex(ValueError, "traction"):
            contact_chart.solve(**self.case)
