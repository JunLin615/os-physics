from unittest import TestCase

import numpy as np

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

    def test_moving_radiation(self):
        job = examples.load("analysis/named_cavity")
        pulse = dict(times_s=[0, 1e-5], mass_per_s=0, heat=dict(friction_heat_to_faces=[.5]),
                     loads=[[], [dict(face=["heater", "skin"], force_N=[100., 0., 0.])]])
        report = import_contact.solve(**job, vibration=dict(stage=1, transient=pulse))
        history = report["result"]["history"]
        sample = report["vibration"]["transient"][-1]
        faces = report["case"]["thermal"]["cavities"][0]["faces"]
        factors = []
        for row, xyz in [(h, np.array(h["structure"]["deformed_m"])) for h in history]+[
                (sample["heat"], history[1]["structure"]["deformed_m"]+np.array(sample["relative_m"]))]:
            geom = row["deformed_cavities"]["0"]
            a, b, c = xyz[faces].transpose(1, 0, 2)
            areas = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
            np.testing.assert_allclose(areas, geom["area_m2"], rtol=1e-12)
            f = np.asarray(geom["view_factors"])
            np.testing.assert_allclose(f.sum(axis=1), 1., atol=3e-13, rtol=0)
            exchange = areas[:, None]*f
            np.testing.assert_allclose(exchange, exchange.T, atol=1e-16)
            factors.append(f[2:4, 12:].sum()/2)
        # By symmetry and reciprocity a centered cube subtends one quarter
        # of a wall's diffuse hemisphere on area average.
        self.assertAlmostEqual(factors[0], .25, delta=.02)
        self.assertGreater(factors[1], .32)
        self.assertGreater(factors[2], .32)
        self.assertLess(report["cavities"][0]["outward_W"][1][1], -.55)
        job["cavities"][0]["geometry"] = "reference"
        frozen = import_contact.solve(**job)
        self.assertGreater(frozen["cavities"][0]["outward_W"][1][1], -.5)
        self.assertNotIn("deformed_cavities", frozen["result"]["history"][1])
