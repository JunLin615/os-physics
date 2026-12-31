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
