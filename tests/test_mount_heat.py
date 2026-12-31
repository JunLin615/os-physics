import unittest

import numpy as np

from os_physics import examples, exchange
from os_physics.project import run


class PulseHeat(unittest.TestCase):
    def test_thermal_response(self):
        data = examples.solve("analysis/mount_supports")
        result = data["vibration"]
        self.assertTrue(result["thermal_feedback"])
        rows = result["transient"]
        initial = np.asarray(rows[0]["temperature_K"])
        areas = np.asarray(data["result"]["weight_m2"])
        mesh = data["case"]["structure"]
        cells = np.asarray(mesh["tetrahedra"])
        face = result["observations"]["optic"]
        exported = exchange._pulse(data)[1]["history"]
        total = 0.
        for i, row in enumerate(rows[1:], 1):
            ledger = row["heat"]
            friction = areas @ (np.asarray(ledger["slip_m"])*.3*row["pressure_Pa"])
            total += friction
            self.assertAlmostEqual(sum(ledger["friction_nodal_J"][:8]), .3*friction, places=15)
            self.assertAlmostEqual(sum(ledger["friction_nodal_J"][8:]), .7*friction, places=15)
            delta = np.asarray(row["temperature_K"])-initial
            # 1 W held for the entire pulse and 2 J/K over 12 equal cells.
            self.assertAlmostEqual(delta[cells].mean()*2, row["time_s"]+total, places=12)
            self.assertLess(row["mismatch_K"][-1], 1e-9)
            self.assertEqual(face["history"][i]["thermal_time_s"], 3+row["time_s"])
            self.assertEqual(exported[i]["temperature_K"], row["temperature_K"])
            self.assertEqual(face["history"][i]["temperature_K"],
                             np.asarray(row["temperature_K"])[face["nodes"]].tolist())
        self.assertGreater(total, 0.)
        u = np.asarray(row["relative_m"])
        weights = np.array([2., 1., 1., 2.])/6
        change = weights @ (u[8::2, 0]-u[:8:2, 0])
        thermal = .02*1e-5*(weights @ (delta[8::2]+delta[:8:2]))/2
        extension = result["tie_extension_m"][0]+change-thermal
        self.assertAlmostEqual(row["tie_tension_N"][0], 1e7*extension, places=8)
        ids = cells[0]
        x = np.asarray(mesh["nodes_m"])[ids]
        grad = np.linalg.solve(x[1:]-x[0], u[ids[1:]]-u[ids[0]])
        expected = 1e9*(grad[0, 0]-2e-5*delta[ids].mean())
        increment = row["stress_Pa"][0][0]-rows[0]["stress_Pa"][0][0]
        self.assertAlmostEqual(increment, expected, places=6)

    def test_unresolved_heat(self):
        job = examples.load("analysis/mount_supports")
        job["vibration"]["transient"]["heat"]["max_coupling"] = 1
        with self.assertRaisesRegex(RuntimeError, "pulse heat unresolved"):
            run(job, "import_contact")

    def test_heater_clocks(self):
        job = examples.load("analysis/mount_supports")
        heat = job["vibration"]["transient"]["heat"]
        heat["heaters"] = [
            dict(face=["hot", "mount"], times_s=[3e-6, 9e-6], increment_W=[-1]),
            dict(face=["cold", "mount"], times_s=[2e-6, 10e-6, 14e-6], increment_W=[2, 3])]
        report = run(job, "import_contact")["vibration"]
        rows = report["transient"]
        self.assertEqual(len(rows), 15)
        ledger = report["pulse_heat"]
        np.testing.assert_allclose(ledger["heater_increment_J"], [-6e-6, 28e-6])
        self.assertAlmostEqual(ledger["input_J"]-ledger["friction_J"], 42e-6, places=15)
        self.assertAlmostEqual(ledger["stored_J"], ledger["input_J"], places=12)
        self.assertEqual(rows[1]["heat"]["heater_increment_W"], [0., 0.])
        self.assertEqual(rows[2]["heat"]["heater_increment_W"], [0., 2.])
        self.assertEqual(rows[3]["heat"]["heater_increment_W"], [-1., 2.])
        self.assertEqual(rows[-1]["heat"]["heater_increment_W"], [0., 0.])
