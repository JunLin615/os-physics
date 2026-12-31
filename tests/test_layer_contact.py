import unittest

from os_physics import examples, layer_contact


class LayerContact(unittest.TestCase):
    def test_cycle(self):
        result = examples.solve("analysis/layer_contact")
        initial, sliding, lifted, seated = result["summary"]
        self.assertGreater(sliding["seats"][1]["slip_work_J"], 0)
        self.assertEqual(lifted["seats"][1]["closed_m2"], 0)
        self.assertAlmostEqual(lifted["conductance_W_K"][1], 20*.0012)
        self.assertAlmostEqual(seated["seats"][1]["closed_m2"], .0012)
        self.assertGreater(seated["conductance_W_K"][1], lifted["conductance_W_K"][1])
        for row in result["result"]["history"]:
            self.assertAlmostEqual(row["imbalance_J"], 0., places=7)
            self.assertAlmostEqual(sum(row["slip_work_J"]), sum(row["friction_nodal_W"]), places=9)

    def test_series(self):
        case = examples.load("analysis/layer_contact")
        case["stages"] = case["stages"][:1]
        case.pop("friction_heat_to_faces")
        for k in ("initial_K", "times_s", "capacity_J_m3K"):
            case["thermal"].pop(k)
        for material in case["materials"].values():
            material.update(alpha_per_K=0., nu=0.)
        for seat in case["interfaces"]:
            seat.update(slope_W_KN=0., background_W_m2K=2000.)
        row = layer_contact.solve(**case)["summary"][0]
        # Three solids and two area resistances in series.
        resistance = (.004/150+.0005+.002/25+2/2000)/.0012
        self.assertAlmostEqual(row["layers"]["cap"]["peak_K"], 300+4*resistance)
        for flow in row["heat_down_W"]:
            self.assertAlmostEqual(flow, 4.)
