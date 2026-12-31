import unittest
import numpy as np
from os_physics import examples, solve


class TensorGrid(unittest.TestCase):
    def test_linear_gradient(self):
        case = examples.load("tensor_grid")
        del case["regions"]["pad"]
        case["regions"]["spreader"]["bricks"] = [0, 1]
        # Kxx=5, Kyx=3, grad T=(100,0,0) gives outward +300 on y-.
        for face, value in (("y-", -300), ("y+", 300)):
            case["fluxes"][face] = dict(source="Synthetic", inward_W_m2=value)
        out = solve(case)
        fields = out["fields"]
        np.testing.assert_allclose(fields["temperature_K"], 300+100*np.array(out["mesh"]["nodes_m"])[:, 0])
        np.testing.assert_allclose(fields["flux_W_m2"], [[-500, -300, 0]]*12, atol=1e-9)

    def test_bonded_and_export(self):
        out = examples.solve("tensor_grid")
        self.assertEqual(out["case"]["structure"]["material_ids"], [0]*6+[1]*6)
        self.assertAlmostEqual(sum(out["fields"]["sink_W"]), .05)
        self.assertEqual(solve(out["case"])["temperature_K"], out["fields"]["temperature_K"])

    def test_pulse(self):
        case = examples.load("tensor_grid")
        for spec in case["regions"].values():
            spec["capacity_J_m3K"] = 1e6
        case.update(times_s=[0, 1, 2], initial_K=300, snapshot_indices=[1])
        case["fluxes"]["x+"]["power_scale"] = [1, 0]
        fields = solve(case)["fields"]
        self.assertEqual(len(fields["snapshots"]), 1)
        self.assertGreater(max(fields["history_K"][1]), max(fields["temperature_K"]))

    def test_unassigned(self):
        case = examples.load("tensor_grid")
        del case["regions"]["pad"]
        with self.assertRaisesRegex(ValueError, "unassigned"):
            solve(case)
