import unittest
import numpy as np

from os_physics.stage_cycle_response import solve
from test_stage_reaction import job


def example():
    case = job(2)
    case["loads"] = [dict(power_W=[0.]*4),dict(power_W=[1.]*4)]
    return dict(job=case,cycles=2,epsilon=1e-5,linear_step=2e-6,
                direction={"stage/motion/initial/velocity_m_rad_s/0/0":1.,
                           "loads/1/power_W/0":100.},
                fields=["stage/pose_m_rad/0/0","solid/temperature_K"])


class CycleResponse(unittest.TestCase):
    def test_two_masses(self):
        sample = solve(**example())["samples"]
        self.assertEqual([r["nominal"]["cycle"] for r in sample],[1,1,2,2])
        for k,row in enumerate(sample,1):
            self.assertTrue(row["matched_event_history"])
            t = row["nominal"]["time_s"]
            x = row["response"]["stage/pose_m_rad/0/0"]
            analytical = np.sin(2000*t)*np.exp(-2000*t)/2000
            self.assertLess(abs(x["central"]-analytical),2e-6)
            self.assertLess(abs(x["forward"]-x["backward"]),1e-12)
            for field in row["response"]:
                np.testing.assert_allclose(row["implicit"]["fields"][field],
                                           row["response"][field]["central"],atol=2e-7,rtol=1e-5)
            self.assertLess(abs(x["central"]-row["implicit"]["fields"]["stage/pose_m_rad/0/0"]),1e-11)
            temp = row["response"]["solid/temperature_K"]["central"]
            self.assertAlmostEqual(np.mean(temp)*100/6,100*.000125*(k//2),6)

    def test_unclosed(self):
        data = example()
        data["job"]["stage"]["travel_m"][-1] = [.001]
        with self.assertRaisesRegex(ValueError,"close"):
            solve(**data)
