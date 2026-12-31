from copy import deepcopy
import unittest

import numpy as np

from os_physics import examples, solve


class ThermalSwitches(unittest.TestCase):
    def test_gate_and_fan(self):
        case = examples.load("thermal-switches")
        before = deepcopy(case)
        out = solve(case)
        self.assertEqual(before, case)
        self.assertEqual(out["times_s"], list(range(7)))
        # Half-cell and film resistances each 0.05 K/W. C = 100 J/K.
        t = [300, 300, 301, 301]
        for bath in (300, 300, 295):
            t.append((10*t[-1]+bath)/11)
        np.testing.assert_allclose(np.ravel(out["history_K"]), t)
        summary = out["switches"]
        self.assertEqual(summary["indices"], [0, 4, 6])
        self.assertEqual(summary["cooling"]["x+"]["ambient_K"]["source"], "Synthetic air")
        self.assertEqual(summary["total"]["paths"]["absorbed_J"]["x+"], [100])
        for a, b, row in zip([0, 4], [4, 6], summary["intervals"]):
            self.assertAlmostEqual(row["stored_J"], 100*(t[b]-t[a]))
            self.assertAlmostEqual(row["environment_J"], row["input_J"]-row["stored_J"])
            self.assertAlmostEqual(row["paths"]["convection_J"][0], row["environment_J"])

    def test_two_regions_and_manual_steps(self):
        case = examples.load("thermal-materials")
        case["split_at_switches"] = True
        face = case["grid"]["faces"]["x+"]
        face["temperature_K"] = dict(source="Synthetic", times_s=[0, 2, 6], law="hold", values=[300, 299])
        case["generation_history"] = dict(pulse=dict(source="Synthetic", frame="local", law="hold",
            times_s=[0, .5, 1, 5], generation_W_m3=[[0, 1e6], [0, 0], [0, 0]]))
        result = solve(case)
        self.assertEqual(result["times_s"], [0, .5, 1, 2, 3, 5])
        case.update(times_s=result["times_s"], split_at_switches=False,
                    extra_power_W=[[4, 0], [4, 0], [0, 0], [0, 0], [0, 3]])
        face["temperature_K"] = [300, 300, 300, 299, 299]
        reference = solve(case)
        np.testing.assert_allclose(result["history_K"], reference["history_K"])
        total = result["switches"]["total"]
        self.assertAlmostEqual(total["input_J"], 10.5)
        self.assertAlmostEqual(sum(total["solid_J"]), total["stored_J"])
        self.assertAlmostEqual(total["paths"]["fixed_face_J"]["x+"][0], total["environment_J"])

    def test_unclocked_maps_and_stream(self):
        case = examples.load("thermal-switches")
        case["grid"]["faces"]["x-"] = dict(external_flux=dict(
            source="Synthetic", axes="yz", frame="local", flux_W_m2=[[[10]], [[-5]]], total_W=[10, -5]))
        case.update(coolant_streams=[dict(nodes=[0], capacity_rate_W_K=[1, 2],
                                          inlet_K=[300, 305], source="Synthetic")],
                    convection=[[0, [0, 1], [300, 300]]])
        out = solve(case)
        self.assertAlmostEqual(out["switches"]["total"]["input_J"], 130)
        self.assertAlmostEqual(out["switches"]["total"]["coolant_J"][0][0],
                               sum(row["coolant_J"][0][0] for row in out["intervals"]))

    def test_invalid_cooling_clock(self):
        for patch in [dict(times_s=[0, 1, 4]), dict(values=[-1, 2]), dict(law="linear"),
                      dict(times_s=[0, 3, 6], values=[1]), dict(source="")]:
            case = examples.load("thermal-switches")
            case["grid"]["faces"]["x+"]["h_W_m2K"].update(patch)
            with self.subTest(patch=patch), self.assertRaises(ValueError):
                solve(case)
