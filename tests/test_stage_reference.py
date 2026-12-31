import json
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import examples, stage_reference
from test_stage_exchange import guided


def example():
    case = guided()
    del case["stage"]["motion"]["servos"]
    case["stage"]["motion"]["times_s"][-1] = .00015
    case["mount"]["initial"] = dict(relative_m=[[0.,0.,0.] for _ in range(4)])
    return dict(job=case, cycles=1, epsilon=.01, scan_s=1e-5, audit_s=1e-8,
                scales={"mount/initial/relative_m/3/2":1e-8})


class Reference(unittest.TestCase):
    def test_direction(self):
        result = stage_reference.solve(**example())
        json.dumps(result, allow_nan=False)
        event, = result["events"]
        def independent(h):
            def ode(t,y):
                z,u,v,w = y
                a,b = np.linalg.solve([[2,.25],[.25,.1]],
                    [1-2e7*z,1-5e6*u-1e7*max(u-5e-8,0)])
                return v,w,a,b
            sol = solve_ivp(ode,[0,.00015],[0,h*1e-8,0,0], method="DOP853",
                            rtol=1e-12,atol=1e-20,events=lambda t,y:y[1]-5e-8)
            return np.array([sol.t_events[0][0],sol.y[1,-1]/1e-8])
        row, = result["comparison"]
        np.testing.assert_allclose([event["shifts_s"][0],row["scaled_transition"][0][0]],
                                   (independent(.001)-independent(-.001))/.002,rtol=1e-6,atol=0)
        sample, = result["discrete"]["samples"]
        self.assertEqual(sample["events"][0]["identity"][0],"solid")
        for key in ("forward","backward"):
            self.assertAlmostEqual(row[key+"_minus_continuous"][0][0],
                                   sample[key][0][0]-row["scaled_transition"][0][0])

    def test_beam(self):
        job = example()["job"]
        stage = examples.load("stage_beam")
        stage.update(travel_m=[[0]*3]*2, motion=dict(times_s=[0,1e-5],velocity_m_s=[[0]*3]*2,
                     initial=dict(pose_m_rad=[[0]*6]*3,velocity_m_rad_s=[[0]*6]*3),max_step_s=1e-6))
        job.update(stage=stage,loads=[{}])
        del job["mount"]["stops"]
        model = stage_reference.assemble(job)["model"]
        q = np.linalg.solve(model["stiffness_N_m"],model["force_N"][0])
        # Tip deflection relative to the translated and rotated beam root.
        self.assertAlmostEqual(q[8]-q[14]-.14*q[10],5*.1**3/(3*50),14)

    def test_exclusions(self):
        with self.assertRaisesRegex(ValueError,"servos"):
            stage_reference.assemble(guided())
