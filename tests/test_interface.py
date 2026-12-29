import unittest
import numpy as np
from benchmarks.interface import slabs
from os_physics import solve


class Interface(unittest.TestCase):
    def test_series(self):
        for left, right in ((1, 2), (3, 2), (2, 3)):
            case = slabs(left, right)
            out = solve(case)
            x = np.asarray(case["structure"]["nodes_m"])[:,0]
            expected = 330 - 1000*x
            expected[2*(left+1)**2:] -= 10
            np.testing.assert_allclose(out["temperature_K"], expected, rtol=0, atol=1e-10)
            report = out["thermal_interfaces"][0]
            self.assertAlmostEqual(report["heat_W"], 1)
            self.assertAlmostEqual(report["max_jump_K"], 10)
            self.assertAlmostEqual(out["balance_W"], 0)

    def test_storage_on_source_side(self):
        case = slabs()
        case.update(times_s=[0,.1,.2,2], capacity_J_m3K=[1e6], power_scale=[1,1,0],
                    initial_K=[300]*len(case["structure"]["nodes_m"]))
        out = solve(case)
        energy = (np.array(out["history_K"])[:,:18] - 300) @ out["capacity_J_K"][:18]
        for change, interval in zip(np.diff(energy), out["intervals"]):
            self.assertAlmostEqual(interval["input_J"] - change, interval["interface_J"][0])
            self.assertAlmostEqual(interval["imbalance_J"], 0)

    def test_invalid_interfaces(self):
        for change in ("duplicate", "uncovered", "reversed", "insulating"):
            case = slabs()
            patch = case["thermal_interfaces"][0]
            if change == "duplicate":
                case["thermal_interfaces"].append(patch)
            elif change == "uncovered":
                patch["a"].pop()
            elif change == "reversed":
                patch["a"][0].reverse()
            else:
                patch["h_W_m2K"] = 0
            with self.assertRaises(ValueError):
                solve(case)
