import unittest

import numpy as np

from os_physics import examples, solve
from os_physics.project import run


class TiePreload(unittest.TestCase):
    def test_loaded_series(self):
        data = examples.solve("analysis/tie_preload")
        self.assertEqual(solve(data["case"]), data["result"])
        for stage, load in enumerate([0, 5]):
            # 10 MN/m tie, each foundation 10 MN/m, pad stack 10/3 MN/m.
            # T = 55 - 10*d = load + 5*d + (10/3)*d for total closure d in µm.
            closure = (55-load)/(10+5+10/3)
            row = data["result"]["history"][stage]
            link = row["structure"]["ties"][0]
            self.assertAlmostEqual(link["separation_change_m"]*1e6, -closure)
            self.assertAlmostEqual(link["tension_N"], 55-10*closure)
            self.assertAlmostEqual(link["energy_J"]*1e6, (55-10*closure)**2/20)
            self.assertAlmostEqual(row["structure"]["foundation_energy_J"]*1e6, 2.5*closure**2)
            self.assertAlmostEqual(row["resultants"][0]["force_N"][0], -10*closure/3)
            left = data["reactions"][stage]["hot"]
            self.assertAlmostEqual(left["foundation_force_N"][0], -5*closure)
            np.testing.assert_allclose(left["foundation_moment_Nm"],
                                       [0, -.025*closure, .025*closure], atol=1e-10)
            self.assertAlmostEqual(row["balance_W"], 0)
        self.assertEqual(data["result"]["history"][2]["structure"]["ties"][0]["tension_N"], 0)

    def test_two_ties_fixed(self):
        job = examples.load("analysis/import_contact")
        tie = dict(a=["hot", "mount"], b=["cold", "mount"], stiffness_N_m=2e6)
        job.update(ties=[tie,tie], stages=[dict(shortening_m=[1e-6,3e-6])])
        result = run(job, "import_contact")
        self.assertAlmostEqual(result["reactions"][0]["hot"]["force_N"][0], -8)
        self.assertAlmostEqual(result["reactions"][0]["cold"]["force_N"][0], 8)

    def test_inputs(self):
        job = examples.load("analysis/tie_preload")
        with self.assertRaisesRegex(ValueError, "shortening_m"):
            run(dict(job, stages=[dict(shortening_m=[])]), "import_contact")
        tie = job["ties"][0]
        for patch in [dict(b=tie["a"]), dict(stiffness_N_m=0)]:
            with self.assertRaisesRegex(ValueError, "tie"):
                run(dict(job, ties=[dict(tie, **patch)]), "import_contact")

    def test_heated_link(self):
        case = examples.load("analysis/tie_preload")
        case["ties"][0].update(alpha_per_K=1e-5, conductance_W_K=.02)
        data = run(case, "import_contact")
        row = data["result"]["history"][0]
        link = row["structure"]["ties"][0]
        np.testing.assert_allclose(link["bearings_K"], [320,290])
        # 20 mm times 10 ppm/K times 5 K makes 1 µm. 4.5 µm effective tightening.
        self.assertAlmostEqual(link["expansion_m"]*1e6, 1, places=6)
        self.assertAlmostEqual(link["tension_N"], 25*4.5/5.5, places=6)
        self.assertAlmostEqual(link["heat_a_to_b_W"], .6)
        self.assertAlmostEqual(sum(row["sink_W"][8:]), .6+sum(row["heat_out_W"]))
        self.assertAlmostEqual(row["balance_W"], 0)

    def test_single_sink_through_tie(self):
        case = examples.load("analysis/tie_preload")
        case["ties"][0].update(conductance_W_K=.1)
        case["pairs"][0].update(slope_W_KN=0, background_W_m2K=0)
        del case["bodies"]["hot"]["fixed_K"]
        row = run(case, "import_contact")["result"]["history"][0]
        np.testing.assert_allclose(row["temperature_K"], 290, atol=1e-8)
        self.assertAlmostEqual(row["structure"]["ties"][0]["heat_a_to_b_W"], 0)
        with self.assertRaisesRegex(ValueError, "tie thermal"):
            del case["bodies"]["cold"]["fixed_K"]
            del case["thermal"]
            run(case, "import_contact")

    def test_pulse(self):
        data = examples.solve("analysis/tie_pulse")
        result = data["result"]
        self.assertEqual(result, solve(data["case"]))
        for row, energy in zip(result["history"], [2, 2, 0], strict=True):
            self.assertAlmostEqual(row["input_J"], energy)
            self.assertAlmostEqual(row["stored_J"], energy)
            self.assertAlmostEqual(row["imbalance_J"], 0)
            link = row["structure"]["ties"][0]
            extension = .2*(np.mean(link["bearings_K"])-300)
            self.assertAlmostEqual(link["tension_N"], 25*(1-extension/5.5), places=6)
        self.assertAlmostEqual(np.dot(result["capacity_J_K"], np.array(row["temperature_K"])-300), 4)
        q = data["case"]["steps"][0]["extra_power_W"]
        xyz = data["case"]["structure"]["nodes_m"]
        np.testing.assert_allclose(np.asarray(q) @ xyz, [0, .01, .01])

    def test_pulse_labels(self):
        case = examples.load("analysis/tie_pulse")
        case["thermal"]["initial_K"]["hot"] = [300]*7
        with self.assertRaisesRegex(ValueError, "local node"):
            run(case, "import_contact")
        case["thermal"]["initial_K"]["hot"].append(300)
        case["stages"][0]["heaters"][0]["face"][1] = "missing"
        with self.assertRaisesRegex(ValueError, "named face"):
            run(case, "import_contact")
