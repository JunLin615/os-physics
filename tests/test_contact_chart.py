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

    def test_solid_reload(self):
        result = examples.solve("analysis/chart_solid")
        solid = result["solid"]
        self.assertAlmostEqual(solid["prior_slip_J"], 1e-5)
        self.assertAlmostEqual(solid["bulk_transfer"]["before_J"], 2.)
        self.assertAlmostEqual(solid["initial_bulk_J"], 2.)
        self.assertEqual(len(solid["piece_index"]), 12)
        start, sliding, opened, end = solid["history"]
        self.assertGreater(start["resultants"][0]["force_N"][2], .03)
        self.assertEqual(opened["state"], ["open"]*12)
        np.testing.assert_allclose(end["resultants"][0]["force_N"], [-10,0,0], atol=1e-8)
        self.assertGreater(sliding["friction_into_bulk_J"], 0.)
        work, energy = solid["prior_slip_J"], solid["initial_bulk_J"]
        for row in solid["history"]:
            total = row["resultants"][0]
            work += sum(row["slip_work_J"])
            energy += row["input_J"]-row["rejected_J"]
            self.assertAlmostEqual(energy, row["bulk_J"])
            self.assertAlmostEqual(work, total["cumulative_slip_work_J"], places=13)
            self.assertAlmostEqual(row["friction_into_bulk_J"], .6*total["slip_work_J"], places=13)
            self.assertAlmostEqual(row["friction_to_support_J"], .4*total["slip_work_J"], places=13)
            np.testing.assert_allclose(np.sum(row["structure"]["reaction_N"], axis=0),
                                       -np.array(total["force_N"]), atol=1e-8)

    def test_bulk_gradient_and_binding(self):
        job = examples.load("analysis/chart_solid")
        path = job["solid_path"]
        path["bulk"]["temperature_K"] = [300+100*x for x,y,z in path["bulk"]["nodes_m"]]
        solid = contact_chart.solve(**job)["solid"]
        self.assertAlmostEqual(solid["initial_bulk_J"], 1.)
        np.testing.assert_allclose(solid["initial_K"], [300,301]*4)
        path["patch"]["faces"].reverse()
        with self.assertRaisesRegex(ValueError, "bind"):
            contact_chart.solve(**job)

    def test_two_solids_variable_capacity(self):
        solid = examples.solve("analysis/chart_pair")["solid"]
        # Integrate c0+s*(T-300) over two 1 cm cubes at 301 and 299 K.
        energy = 2+.005-1-.01
        self.assertAlmostEqual(solid["bulk_transfer"]["before_J"], energy)
        self.assertAlmostEqual(solid["initial_bulk_J"], energy)
        for i, row in enumerate(solid["history"]):
            force = row["resultants"][0]["force_N"]
            # Two axial compliances in series with the interface, nu=0.
            pressure = 2e-6/(.01/1e9+.01/2e9+1e-11)
            self.assertAlmostEqual(force[0], 0 if i == 2 else -1e-4*pressure)
            reactions = np.array(row["structure"]["reaction_N"]).reshape(2, 8, 3)
            np.testing.assert_allclose(reactions.sum(axis=1), [-np.array(force), force], atol=1e-8)
            work = sum(row["slip_work_J"])
            energy += work
            self.assertAlmostEqual(row["bulk_J"], energy, places=10)
            self.assertEqual(row["friction_to_support_J"], 0.)
            heat = np.array(row["friction_nodal_W"]).reshape(2, 8).sum(axis=1)*.01
            np.testing.assert_allclose(heat, work*np.array([.6, .4]), atol=1e-14)
        self.assertGreater(energy, 0.99501)

    def test_other_face_order(self):
        job = examples.load("analysis/chart_pair")
        job["solid_path"]["patch"]["other"][0].reverse()
        with self.assertRaisesRegex(ValueError, "coincident"):
            contact_chart.solve(**job)

    def test_snapshot_rebuild(self):
        import json
        job = examples.load("analysis/chart_pair")
        for key in ("reference", "rebuilt"):
            job[key]["chart_m"] = (2*np.array(job[key]["chart_m"])).tolist()
        result = contact_chart.solve(**job, snapshot_step=1)
        saved = json.loads(json.dumps(result["snapshot"], allow_nan=False))
        path = job["solid_path"]
        path.update(bulk=saved.pop("bulk"), steps=path["steps"][2:])
        path["thermal"]["times_s"] = [0, .01, .02]
        next_run = contact_chart.solve(**saved, rebuilt=job["rebuilt"], solid_path=path,
                                       snapshot_step=-1)
        before = result["solid"]["history"][1]
        total = before["resultants"][0]
        ledger = next_run["ledger"]["common_new"]
        self.assertAlmostEqual(ledger["dissipated_J"], total["cumulative_slip_work_J"], places=13)
        np.testing.assert_allclose(ledger["force_N"], total["force_N"])
        self.assertAlmostEqual(ledger["enthalpy_J"], .0006)
        self.assertEqual(len(saved["state"]["anchor_m"]), 24)
        np.testing.assert_allclose(np.array(saved["state"]["anchor_m"])[::2],
                                   np.array(before["anchor_m"])[:, [2, 1]], atol=1e-16)
        self.assertAlmostEqual(next_run["solid"]["initial_bulk_J"], before["bulk_J"], places=11)
        for old, new in zip(result["solid"]["history"][2:], next_run["solid"]["history"]):
            self.assertAlmostEqual(old["bulk_J"], new["bulk_J"], places=11)
            np.testing.assert_allclose(old["resultants"][0]["force_N"],
                                       new["resultants"][0]["force_N"], atol=1e-8)

    def test_open_snapshot(self):
        job = examples.load("analysis/chart_solid")
        saved = contact_chart.solve(**job, snapshot_step=2)["snapshot"]
        self.assertTrue(all(saved["state"]["open"]))
        self.assertGreater(max(saved["state"]["slip_m"]), 1e-6)
        self.assertEqual(sum(saved["state"]["pressure_Pa"]), 0.)
