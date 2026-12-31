import json
import unittest
import numpy as np

from os_physics.stage_reaction import coupled
from test_stage_exchange import guided


def impact(delay=False):
    case = guided()
    case["mount"]["stops"][0]["gap_m"] = 0.
    motion = case["stage"]["motion"]
    motion["thermal"] = dict(initial_K=300., capacity_J_K=.02)
    count = 1+int(delay)
    case["stage"]["travel_m"] = [[0]]*(1+count)
    motion.update(times_s=[1e-5*i for i in range(count+1)], velocity_m_s=[[0]]*(1+count))
    case["loads"] = [{}]*int(delay) + [dict(
        impulse_N_s=[[0]*3]*3 + [[0,0,.001]],
        impact=dict(indices=[0], restitution=.5, gap_tolerance_m=1e-14,
                    stage_fraction=.3, weights=[0,0,0,1]))]
    return case


class Impact(unittest.TestCase):
    def test_two_inertias(self):
        for delay in (False,True):
            job = impact(delay)
            result = coupled(**job)
            if delay:
                state = json.loads(json.dumps(coupled(**job, budget=1)["checkpoint"]))
                page = coupled(**job, checkpoint=state)
                self.assertEqual(page["intervals"], result["intervals"][1:])
            row = result["intervals"][-1]
            hit = row["impulse"]
            # Eliminate carriage velocity by conservation of momentum.
            m = .1 - .25**2/2
            speed = (.001-.25*.001/2)/m
            loss = .5*m*speed**2*(1-.5**2)
            self.assertAlmostEqual(hit["contact_N_s"][0],1.5*m*speed,15)
            self.assertAlmostEqual(hit["closing_after_m_s"][0],-.5*speed,15)
            self.assertAlmostEqual(hit["stage_jump_m_rad_s"][2],(.001+.25*.5*speed)/2,15)
            self.assertLess(abs(hit["residual_J"]),1e-18)
            self.assertAlmostEqual(hit["loss_J"],loss,16)
            end = row["stage"]["samples"][-1]
            self.assertAlmostEqual(end["temperature_K"],300+.3*loss/.02,11)
            self.assertLess(abs(end["thermal_imbalance_J"]),1e-14)
            self.assertAlmostEqual(np.mean(result["pulse"]["steps"][-1]["temperature_K"]),
                                   300+.7*loss/50,11)

    def test_two_normals(self):
        job = impact()
        job["mount"]["structure"]["fixed"] = list(range(9)) + [10]
        job["mount"]["stops"].append(dict(job["mount"]["stops"][0], axis=[1,0,0]))
        job["loads"][0]["impact"]["indices"] = [0,1]
        job["loads"][0]["impulse_N_s"][-1][0] = .0001
        hit = coupled(**job)["intervals"][0]["impulse"]
        self.assertGreater(min(hit["contact_N_s"]), 0.)
        np.testing.assert_allclose(hit["closing_after_m_s"], -.5*np.array(hit["closing_before_m_s"]))
        self.assertLess(abs(hit["residual_J"]),1e-18)

    def test_receding(self):
        job = impact()
        job["loads"][0]["impulse_N_s"][-1][2] = -.001
        hit = coupled(**job)["intervals"][0]["impulse"]
        self.assertEqual(hit["contact_N_s"], [0.])
        self.assertEqual(hit["loss_J"], 0.)

    def test_open(self):
        job = impact()
        job["mount"]["stops"][0]["gap_m"] = 1e-9
        with self.assertRaisesRegex(ValueError,"gap tolerance"):
            coupled(**job)
