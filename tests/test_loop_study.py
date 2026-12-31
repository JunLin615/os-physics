import unittest

import numpy as np

from os_physics import examples, project


class LoopStudy(unittest.TestCase):
    def test_two_clocks(self):
        job = examples.load("analysis/thermal_loop")
        out = project.run(job, "thermal_loop")
        self.assertEqual(out["load_indices"],[0,2,4])
        self.assertEqual(out["times_s"],[0,.25,.75,1,2])
        self.assertAlmostEqual(out["totals"]["stored_J"],3.)
        # Independent five-volume implicit energy balance. The pressure
        # pair gives 50 kPa / (2e11 Pa s/m³) * 4e6 J/(m³ K) = 1 W/K.
        state = np.array([300.,300.,300.,300.,299.])
        for dt,q,watts,T in zip([.25,.5,.25,1.],[1,-1,-1,0],[4,4,0,0],out["history_K"][1:]):
            storage = np.diag([2,3,1,2,5])/dt
            system = storage+np.array([[1.5,-1,0,-.5,0],[-1,3,-2,0,0],
                                       [0,-2,2,0,0],[-.5,0,0,.5,0],[0,0,0,0,0]])
            system[2:,2:] += abs(q)*(np.eye(3)-np.roll(np.eye(3),q,axis=0))
            state = np.linalg.solve(system,storage@state+[watts,0,0,0,0])
            np.testing.assert_allclose(state,T,rtol=0,atol=1e-10)
        job["cooling"]["flow_times_s"][-1] = 3
        with self.assertRaisesRegex(ValueError,"flow_times_s"):
            project.run(job,"thermal_loop")

    def test_bath_clock(self):
        job = examples.load("analysis/thermal_loop")
        job["network"].update(links=[],convection=[[0,[0,2],[300,299]]])
        out = project.run(job,"thermal_loop")
        # Isolated 2 J/K wall reaches 301.5 K, then cools in two implicit steps.
        np.testing.assert_allclose(np.asarray(out["history_K"])[:,0],[300,300.5,301.5,301,300])
        self.assertAlmostEqual(out["totals"]["environment_J"],3.,places=9)

    def test_saved_wear(self):
        job = examples.load("analysis/wear_study")
        out = project.run(job,"wear_study")
        self.assertAlmostEqual(out["summary"][0]["seats"][1]["force_N"][2],
                               .04**2*(2*np.sqrt(2)-2)*41200)
        archived = dict(stage=out["initial_stage"],continuation=job["continuation"])
        self.assertEqual(project.run(archived,"wear_study")["summary"],out["summary"])
