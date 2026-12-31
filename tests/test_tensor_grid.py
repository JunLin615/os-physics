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

    def test_resistive_plane(self):
        case = examples.load("tensor_grid")
        case["regions"]["spreader"]["conductivity_W_mK"] = 5
        case["interfaces"] = [dict(axis="x", index=1, h_W_m2K=1000)]
        result = solve(case)
        f = result["fields"]
        joint, = f["thermal_interfaces"]
        self.assertAlmostEqual(joint["heat_W"], -.05)
        self.assertAlmostEqual(joint["mean_jump_K"], -.5)
        self.assertAlmostEqual(max(f["temperature_K"]), 302.5)
        displacement = np.array(f["structure"]["displacement_m"])
        np.testing.assert_array_equal(displacement[result["case"]["bonded_nodes"]], displacement)
        self.assertEqual(result["cost"]["mechanical_dofs"], 36)
        self.assertEqual(result["cost"]["thermal_nodes"], 16)
        self.assertLess(f["structure"]["residual_N"], 1e-9)

    def test_switched_energy(self):
        result = examples.solve("tensor-cooling")
        f = result["fields"]
        audit = result["requested"]
        self.assertEqual(f["times_s"], [0, .5, 1.5, 2, 3, 4])
        self.assertEqual([row["index"] for row in f["snapshots"]], [0, 3, 5])
        self.assertAlmostEqual(f["thermal_baths"][0]["area_m2"], .0001)
        ledger = audit["total"]
        self.assertAlmostEqual(ledger["input_J"], .05*(.5 + 2.5*.5))
        d = np.array(f["temperature_K"])[result["mesh"]["tetrahedra"]]-300
        stored = np.sum(1e6*d + 1000*d*d)*1e-6/24
        self.assertAlmostEqual(stored, ledger["stored_J"])
        self.assertAlmostEqual(stored+ledger["sink_J"], ledger["input_J"])
        self.assertGreater(ledger["radiation_J"][0], 0)
        self.assertEqual(result["cost"]["mechanical_solves"], 3)
        self.assertGreater(result["cost"]["newton_iterations"], 5)
        self.assertEqual(solve(result["case"])["history_K"], f["history_K"])

    def test_mirrored_intersection(self):
        case = examples.load("tensor_grid")
        case["grid"].update(shape=[2, 2, 2], mirror_axes="xyz")
        case["regions"]["spreader"]["bricks"] = list(range(1, 8))
        case["interfaces"] = [dict(axis=a, index=1, h_W_m2K=1000) for a in "xyz"]
        out = solve(case)
        self.assertEqual(out["cost"]["thermal_nodes"], 64)
        self.assertEqual(out["cost"]["mechanical_dofs"], 81)
        self.assertAlmostEqual(sum(out["fields"]["sink_W"]), .05)
        case["cooling"] = {"off": dict(face="x+", bricks=[0], h_W_m2K=1, bath_K=300)}
        with self.assertRaisesRegex(ValueError, "touch"):
            solve(case)

    def test_fan_factorization_and_clock(self):
        case = examples.load("tensor_grid")
        for spec in case["regions"].values():
            spec["capacity_J_m3K"] = 1e6
        case.update(initial_K=300, times_s=[0, 4], fixed_K={}, fluxes={})
        fan = dict(source="Synthetic fan", times_s=[0, 1, 2, 3, 4], law="hold", values=[0, 50, 50, 0])
        case["cooling"] = {"tip": dict(face="x+", h_W_m2K=fan, bath_K=290)}
        result = solve(case)
        self.assertEqual(result["cost"]["scheduled_bath_builds"], 3)
        self.assertGreater(result["cost"]["max_linear_csr_bytes"], result["cost"]["max_linear_nnz"]*8)
        last = 300
        for step, h in zip(result["fields"]["intervals"], fan["values"]):
            case.update(initial_K=last, times_s=[0, 1], cooling={} if not h else {
                "tip": dict(face="x+", h_W_m2K=h, bath_K=290)})
            independent = solve(case)["fields"]
            last = independent["temperature_K"]
            self.assertAlmostEqual(step["bath_J"][0], independent["intervals"][0]["sink_J"])
        np.testing.assert_allclose(last, result["fields"]["temperature_K"], atol=1e-11, rtol=0)
