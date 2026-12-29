from copy import deepcopy
import unittest
import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.tank_wall import case
from os_physics.calorimetry import solve


class TankLedger(unittest.TestCase):
    def test_transfer(self):
        data = case()
        original = deepcopy(data)
        report = solve(**data)
        self.assertEqual(data,original)
        ledger = report["mass_balance"]["tank"]["attempts"][0]["ledger"]
        self.assertEqual(ledger["raw_log_J"],report["coolant_J"])
        np.testing.assert_allclose(ledger["wall_transfer_J"],ledger["wall_storage_J"],atol=1e-9)
        np.testing.assert_allclose(ledger["imbalance_J"],0,atol=1e-9)
        # Independently solve temperature equations to recover final-window
        # storage from the physical input, without using reported parameters.
        cold = [1,3,2,2]*2+[1,3,5,2,1,1,4,3,1]
        warm = [3,1,2]*4+[3,4,1,2,3]
        def h(t):
            return 1000*(t-300)+5*(t-300)**2
        def rhs(t,z):
            liquid,wall = z
            a,b = [np.interp(t,np.arange(17),samples) for samples in (cold,warm)]
            q = 2*(liquid-wall)
            return [(b*h(320)-(a+b)*h(liquid)-1000*q)/(8*(1000+10*(liquid-300))),q/6]
        y = solve_ivp(rhs,[0,16],[310,310],t_eval=[12,16],method="DOP853",
                      rtol=1e-12,atol=1e-12,max_step=.05).y
        liquid = .008*np.diff(h(y[0]))[0]
        wall = 6*np.diff(y[1])[0]
        test = ledger["test"]
        self.assertAlmostEqual(test["liquid_storage_J"],liquid,places=5)
        self.assertAlmostEqual(test["wall_storage_J"],wall,places=5)
        self.assertAlmostEqual(test["exported_J"],-liquid-wall,places=5)
        self.assertEqual(test["model_direction"],"negative")
        self.assertEqual(test["raw_direction"],"positive")
        terms = ["meter_difference_J","probe_residual_J","sampling_J","lag_J"]
        self.assertAlmostEqual(sum(test[k] for k in terms),test["raw_log_J"]-test["exported_J"])

    def test_dense_and_held_out(self):
        data = case(samples_per_s=8)
        ledger = solve(**data)["mass_balance"]["tank"]["attempts"][0]["ledger"]
        self.assertLess(abs(ledger["test"]["sampling_J"]),.01)
        self.assertAlmostEqual(ledger["test"]["lag_J"],-.36527544,places=6)
        data["mass_balance"]["fit"]["search"]["sigma_multiplier"] = 20
        lines = data["outlet"]["csv_text"].splitlines()
        lines[-1] = "16,312"
        data["outlet"]["csv_text"] = "\n".join(lines)
        changed = solve(**data)["mass_balance"]["tank"]["attempts"][0]["ledger"]
        self.assertAlmostEqual(changed["test"]["exported_J"],ledger["test"]["exported_J"])
        self.assertGreater(changed["test"]["probe_residual_J"],.1)
        self.assertEqual(changed["test"]["model_direction"],"unresolved")
