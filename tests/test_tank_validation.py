import unittest

from benchmarks.tank_validation import case
from os_physics.calorimetry import solve


class TankValidation(unittest.TestCase):
    def test_thermal_and_discharge(self):
        audit = solve(**case())["mass_balance"]
        item = audit["tank"]["attempts"][0]
        self.assertAlmostEqual(item["inventory_kg"],.008)
        self.assertLess(item["test_rmse_K"],1e-8)
        self.assertEqual(item["thermal_only"]["rank"],4)
        self.assertEqual(item["joint"]["rank"],5)
        self.assertEqual(audit["fit"]["validated"]["indices"],[0])
        self.assertLess(audit["fit"]["attempts"][0]["test_rmse_kg"],1e-14)

    def test_blind(self):
        data = case()
        audit = data["mass_balance"]
        audit["outlet_rate"]["csv_text"] = audit["outlet_rate"]["csv_text"].replace("16,4","16,6")
        lines = data["outlet"]["csv_text"].splitlines()
        lines[-1] = "16,"+str(float(lines[-1].split(",")[1])+1)
        data["outlet"]["csv_text"] = "\n".join(lines)
        result = solve(**data)["mass_balance"]
        self.assertEqual(result["fit"]["validated"]["indices"],[0])
        item = result["fit"]["attempts"][0]
        self.assertAlmostEqual(item["test_rmse_kg"],.0005)
        self.assertLess(item["holdout_rmse_kg"],1e-14)
        tank = result["tank"]["attempts"][0]
        self.assertAlmostEqual(tank["inventory_kg"],.008)
        self.assertAlmostEqual(tank["test_rmse_K"],.5)

    def test_unexcited(self):
        data = case()
        for feed in data["feeds"].values():
            feed["inlet"]["csv_text"] = "s,v\n0,310\n16,310"
        data["outlet"]["csv_text"] = "s,v\n"+"".join(f"{i},310\n" for i in range(17))
        tank = solve(**data)["mass_balance"]["tank"]
        self.assertEqual(tank["attempts"][0]["status"],"unresolved_inventory")

    def test_masks(self):
        data = case()
        search = data["mass_balance"]["fit"]["search"]
        search["test_intervals"] = [11,12]
        with self.assertRaisesRegex(ValueError,"holdout"):
            solve(**data)
        search["test_intervals"] = [12,13]
        with self.assertRaisesRegex(ValueError,"consecutive"):
            solve(**data)
