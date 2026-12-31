from unittest import TestCase

from os_physics import examples, import_contact


class NamedCavity(TestCase):
    def test_group_energy(self):
        report = examples.solve("analysis/named_cavity")
        spec = report["case"]["thermal"]["cavities"][0]
        self.assertEqual(spec["emissivity"], [1.]*12+[.6]*12)
        cavity = report["cavities"][0]
        self.assertEqual(cavity["groups"][0], ["shell", "left"])
        for row, power in zip(report["result"]["history"], cavity["outward_W"], strict=True):
            self.assertAlmostEqual(sum(power), 0.)
            self.assertAlmostEqual(sum(power[3:]), sum(row["cavity_out_W"][0][12:]))
            self.assertAlmostEqual(sum(power[3:]), 2.68, delta=.02)
            self.assertAlmostEqual(row["imbalance_J"], 0.)
            self.assertGreater(row["bath_out_W"][0], 0.)

    def test_reject_conflicts(self):
        job = examples.load("analysis/named_cavity")
        spec = job["cavities"][0]
        spec["emissivity"] = .8
        with self.assertRaisesRegex(ValueError, "group_emissivity"):
            import_contact.compile_case(**job)
        del spec["emissivity"]
        spec["groups"][0][1] = "missing"
        with self.assertRaisesRegex(ValueError, "surface group"):
            import_contact.compile_case(**job)
