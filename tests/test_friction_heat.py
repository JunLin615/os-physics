import unittest
import numpy as np
from benchmarks.friction_heat import stroke
from benchmarks.nonmatching import contact
from os_physics import solve


class FrictionHeat(unittest.TestCase):
    def test_constant_pressure(self):
        for share in (0., .25, .5, 1.):
            case = stroke(share)
            case["relaxation"] = .5
            steps = solve(case)["history"]
            rows = [s["resultants"][0] for s in steps]
            np.testing.assert_allclose([r["slip_work_J"] for r in rows],
                                       [0, 21e-6, 0, 0, 12e-6], atol=1e-18)
            np.testing.assert_allclose([r["shear_elastic_J"] for r in rows],
                                       [2e-6, 4.5e-6, 4.5e-6, 0, 4.5e-6], atol=1e-18)
            np.testing.assert_allclose([r["cumulative_slip_work_J"] for r in rows],
                                       [0, 21e-6, 21e-6, 21e-6, 33e-6])
            self.assertAlmostEqual(steps[1]["temperature_K"][1]-300, share*7e-6/1.025, places=12)
            self.assertAlmostEqual(steps[1]["input_W"], share*84e-6, places=14)
            self.assertAlmostEqual(steps[1]["friction_external_W"], (1-share)*84e-6, places=14)
            for step in steps:
                self.assertLess(abs(step["imbalance_J"]), 1e-12)

    def test_open_and_reseat(self):
        case = stroke(1.)
        case["steps"][2]["support_m"] = [[2e-6, 0, 0]]
        case["steps"][3] = {}
        steps = solve(case)["history"]
        for s in steps[2:]:
            self.assertEqual(sum(s["slip_m"]), 0.)
            self.assertEqual(s["input_W"], 0.)
            self.assertEqual(s["resultants"][0]["shear_elastic_J"], 0.)

    def test_nonmatching(self):
        case = contact(1, 2)
        loads = np.zeros_like(case["structure"]["nodes_m"])
        for face in case["patches"][0]["faces"]:
            loads[face, 1] += 50/6
        case["steps"].append(dict(loads_N=loads.tolist()))
        case["thermal"].update(initial_K=[300.]*len(loads), capacity_J_m3K=[1e6],
                               fixed_K={}, times_s=[0, 1, 1.5])
        case["friction_heat_to_faces"] = [.3]
        step = solve(case)["history"][-1]
        work = sum(step["slip_work_J"])
        self.assertGreater(work, 0.)
        power = step["friction_nodal_W"]
        np.testing.assert_allclose([sum(power[:8]), sum(power[8:])], np.array([.3, .7])*work/.5)
        self.assertEqual(step["friction_external_W"], 0.)
        self.assertAlmostEqual(step["stored_J"], work, places=11)

    def test_opt_in(self):
        case = stroke(1.1)
        with self.assertRaisesRegex(ValueError, "fractions"):
            solve(case)
        case = contact(1, 2)
        case["friction_heat_to_faces"] = [.5]
        with self.assertRaisesRegex(ValueError, "transient"):
            solve(case)
        case = stroke(.5)
        del case["friction_heat_to_faces"]
        step = solve(case)["history"][1]
        self.assertEqual(step["input_W"], 0.)
        self.assertAlmostEqual(sum(step["slip_work_J"]), 21e-6)
