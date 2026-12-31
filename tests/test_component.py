import unittest
import numpy as np
from os_physics import examples, solve


class Components(unittest.TestCase):
    def test_bracket_force_and_moment(self):
        case = examples.load("bracket")
        result = solve(case)
        reactions = result["result"]["cartesian"]
        g = 2700*9.81
        arm = .06*.02*.005*g
        leg = .008*.02*.045*g
        np.testing.assert_allclose(reactions["force_N"], [0, 0, 5+arm+leg], atol=1e-8)
        np.testing.assert_allclose(reactions["moment_Nm"],
            [.015*5+.01*(arm+leg), -.0525*5-.03*arm+.004*leg, 0], atol=1e-9)
        self.assertAlmostEqual(result["result"]["anchors"]["base"]["mean_temperature_K"],
                               300+1/(3000*.008*.02))

    def test_pulse_ledger(self):
        r = examples.solve("spreader")
        ledger = r["summary"]["net_J"]
        self.assertAlmostEqual(ledger["input_J"], 120.)
        self.assertAlmostEqual(ledger["sink_J"]+ledger["stored_J"], 120.)
        self.assertEqual(np.argmax(r["summary"]["sampled_max_K"]), 5)
        self.assertEqual(len(r["result"]["fields"]["snapshots"]), 2)

    def test_uniform_through_stack(self):
        case = examples.load("spreader")
        del case["ports"]["chip"]["fractions"]
        area = .04**2
        case["thermal"] = dict(reference_K=300, fixed_K={"bath":300}, observe="chip",
            conductivity_W_mK={"metal":150, "ceramic":25}, absorption=None,
            additional_sources=case["thermal"]["additional_sources"])
        del case["thermal"]["additional_sources"]["chip"]["power_scale"]
        expected = 300+4/area*(.004/150+.002/25)
        self.assertAlmostEqual(solve(case)["summary"]["peak_final_K"], expected)
        case["ports"]["chip"]["fractions"] = [[.01,0],[1,1]]
        with self.assertRaisesRegex(ValueError, "window_m"):
            solve(case)

    def test_reject_ambiguous_geometry(self):
        case = examples.load("bracket")
        case["layers"][0]["name"] = "heel"
        with self.assertRaisesRegex(ValueError, "distinct layer"):
            solve(case)

    def test_joint_design(self):
        rows = examples.solve("analysis/spreader_design")["rows"]
        self.assertEqual([r["values"]["settled_s"] for r in rows], [150, None, 40])
        self.assertLess(rows[2]["delta"]["target_K"], 0)
        self.assertIsNone(rows[1]["delta"]["settled_s"])

    def test_settling_requires_entire_tail(self):
        from os_physics.component import _settling
        fields = dict(times_s=[0, 1, 3, 6], history_K=[[300], [300], [301], [300]],
                      snapshots=[dict(structure=dict(displacement_m=[[v, 0, 0]]))
                                 for v in [0, 0, .1, 0]])
        output = dict(summary={}, result=dict(fields=fields))
        _settling(output, start_s=0, dwell_s=1, limit_K=.5)
        self.assertEqual(output["summary"]["settling"]["status"], "short_dwell")
        _settling(output, start_s=1, dwell_s=0, limit_K=2, limit_m=.05)
        self.assertEqual(output["summary"]["settling"]["elapsed_s"], 5)
        _settling(output, start_s=1, dwell_s=5, limit_K=2)
        self.assertEqual(output["summary"]["settling"]["elapsed_s"], 0)

    def test_perforated_bracket(self):
        case = examples.load("bracket")
        case["holes"] = [[[.25, .25], [.5, .75]]]
        r = solve(case)["result"]
        weight = 2700*9.81*(.06*.02*.005*.875+.008*.02*.045)
        self.assertAlmostEqual(r["cartesian"]["force_N"][2], 5+weight)
        self.assertAlmostEqual(r["anchors"]["base"]["mean_temperature_K"],
                               300+1/(3000*.008*.02))

    def test_perforated_bond(self):
        case = examples.load("analysis/spreader_design")["base"]
        del case["settling"]
        case["thermal"] = examples.load("analysis/spreader_design")["base"]["settling"]["steady_thermal"]
        case["holes"] = [[[1/3, 1/3], [2/3, 2/3]]]
        with self.assertRaisesRegex(ValueError, "no full triangles"):
            solve(case)
        del case["ports"]["chip"]["fractions"]
        r = solve(case)
        self.assertAlmostEqual(r["result"]["anchors"]["chip"]["area_m2"], .04**2*8/9)
        del r["model"]["parts"]["base"]["holes"]
        with self.assertRaisesRegex(ValueError, "holes must match"):
            solve(r["model"])

    def test_perforated_pad_resistance_and_compression(self):
        case = examples.load("perforated")
        for material in case["materials"].values():
            material.update(nu=0, alpha_per_K=0)
        r = solve(case)
        area = .04**2*.75
        self.assertAlmostEqual(r["summary"]["peak_final_K"],
                               300+4/area*(.004/150+.0005+.002/25))
        dz = r["result"]["anchors"]["chip"]["mean_displacement_m"][2]
        expected = -10/area*(.004/7e10+.0005/5e6+.002/2e11)
        self.assertAlmostEqual(dz/expected, 1, places=7)
