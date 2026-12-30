import json
from pathlib import Path
import unittest

from os_physics import solve


class Fit(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/monitor_bracket.json").read_text())
        self.case["fit_motion"] = True

    def test_reconstruct(self):
        data = self.case
        r = solve(data)
        fit = r["motion_fit"]
        self.assertEqual(fit["status"], "both_signs")
        self.assertLess(fit["witnesses"][0]["angle_rad"][1], 0)
        self.assertGreater(fit["witnesses"][1]["angle_rad"][0], 0)
        for w in fit["witnesses"]:
            a, v = w["acceleration_m_s2"], w["initial_speed_m_s"]
            self.assertLessEqual(abs(a), data["acceleration_m_s2"])
            for t in (0, r["latest_available_s"]):
                self.assertLessEqual(abs(v+a*t), data["speed_m_s"]+1e-20)
            def position(t):
                return t*(v+a*t/2)
            for i, gate in enumerate(data["shutters"]):
                value = w["far_m"] if i == 1 else w["near_m"]+w["near_bias_m"]
                self.assertLessEqual(abs(w["local_m"][i]), data["local_error_m"][i])
                # Simpson's rule integrates each quadratic exactly.
                z = sum(m*(position(l)+4*position((l+h)/2)+position(h))/6 for l,h,m in gate)
                value += w["local_m"][i]+z/sum(m for l,h,m in gate)
                self.assertAlmostEqual(value, data["readings_m"][i], delta=1e-21)
            angle = (w["near_m"]-w["far_m"])/data["baseline_m"]
            self.assertAlmostEqual(angle, w["angle_rad"][0], delta=1e-20)

    def test_incompatible(self):
        r = solve(dict(self.case, speed_m_s=2e-7))
        self.assertLess(r["interval_rad"][0], 0)
        self.assertEqual(r["motion_fit"]["status"], "incompatible_near_readings")
        self.assertAlmostEqual(r["motion_fit"]["necessary_speed_m_s"], 795e-9/.551, delta=1e-20)

    def test_degenerate(self):
        data = dict(self.case, speed_m_s=0, acceleration_m_s2=0, readings_m=[0, 1, 0],
                    local_error_m=[0]*3, differential_bias_m=0, baseline_m=1)
        fit = solve(data)["motion_fit"]
        self.assertEqual(fit["status"], "witnessed")
        self.assertEqual(fit["witnesses"][0]["angle_rad"], [-1., -1.])
        with self.assertRaises(ValueError):
            solve(dict(data, fit_motion=1))

    def test_conditioned_velocity(self):
        for v in (2e-6, 1.6e-6):
            r = solve(dict(self.case, speed_panels=8, speed_m_s=v))
            a, b = r["conditioned"]["interval_rad"]
            self.assertGreater(r["interval_rad"][1], 0)
            self.assertEqual(b > 0, v == 2e-6)
            self.assertTrue(r["motion_fit"]["witnesses"])
            for w in r["motion_fit"]["witnesses"]:
                self.assertLessEqual(a, w["angle_rad"][0])
                self.assertGreaterEqual(b, w["angle_rad"][1])
        r = solve(dict(self.case, speed_panels=4, speed_m_s=2e-7))
        self.assertIsNone(r["conditioned"]["interval_rad"])

    def test_affine_speed(self):
        # Constant velocity 1, all three readings from a single translation.
        r = solve(dict(self.case, shutters=[[[t,t,1]] for t in range(3)],
                       readings_m=[0,1,2], speed_m_s=1, acceleration_m_s2=0,
                       local_error_m=[0]*3, jitter_s=[0]*3, differential_bias_m=0,
                       speed_panels=2))
        self.assertEqual(r["conditioned"]["interval_rad"], [0.,0.])
