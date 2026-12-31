import unittest
import numpy as np

from os_physics.stage_continuous import solve


def capture():
    return dict(mass_kg=np.eye(2), stiffness_N_m=[[1,-1],[-1,1]], damping_Ns_m=np.zeros((2,2)),
                times_s=[0,.3,.8],force_N=np.zeros((2,2)),normals=[[1,0]],gaps_m=[0],
                stops_N_m=[100],scan_s=.01,initial_m=[-.25,.75],initial_m_s=[1,-1],
                restitution=[0],direction=dict(initial_m_s=[1,-1],stiffness_N_m=[[2,-2],[-2,2]]))


class Capture(unittest.TestCase):
    def test_release(self):
        # Free relative mode at sqrt(2), then just one unit mass on one spring.
        # Direction scales frequencies and initial velocities together.
        data = solve(**capture())
        a,b = data["events"]
        t = (np.arccos(.5/np.sqrt(3))-np.arctan(np.sqrt(2)))/np.sqrt(2)
        self.assertAlmostEqual(a["time_s"],t,12)
        self.assertAlmostEqual(a["shift_s"],-t,12)
        self.assertAlmostEqual(a["loss_J"],5.5/8,12)
        self.assertAlmostEqual(a["delta_loss_J"],5.5/4,12)
        end = t+np.arctan(1/np.sqrt(5.5))
        self.assertAlmostEqual(b["time_s"],end,12)
        self.assertAlmostEqual(b["shift_s"],-end,12)
        held,free = data["samples"]
        s = .3-t
        force = .5*(np.cos(s)-np.sqrt(5.5)*np.sin(s))
        rate = -.5*(np.sin(s)+np.sqrt(5.5)*np.cos(s))
        self.assertAlmostEqual(held["reaction_N"],force,12)
        self.assertAlmostEqual(held["delta_reaction_N"],2*force+.3*rate,12)
        self.assertFalse(free["captured"])
        np.testing.assert_allclose(free["delta_m"],.8*np.array(free["v_m_s"]),atol=1e-13)

    def test_command(self):
        data = capture()
        data["force_N"][1,0] = -1
        out = solve(**data)
        self.assertEqual(out["events"][1]["release"],"command")
        self.assertEqual(out["events"][1]["shift_s"],0.)

    def test_coupled(self):
        # Condensing the free second mass gives effective inertia 2-b².
        data = capture()
        data.update(mass_kg=[[2,.5],[.5,1]], stiffness_N_m=np.zeros((2,2)),
                    force_N=[[2,1],[2,1]], initial_m_s=[0,0], times_s=[0,.9,1.],
                    direction=dict(mass_kg=[[0,1],[1,0]]))
        result = solve(**data)
        sample = result["samples"][-1]
        self.assertTrue(sample["captured"])
        self.assertAlmostEqual(sample["reaction_N"],1.5)
        self.assertAlmostEqual(sample["delta_reaction_N"],-1.)
        self.assertAlmostEqual(sample["delta_m"][0],0.)
        self.assertAlmostEqual(sample["delta_m_s"][0],0.)

    def test_joint(self):
        job = dict(mass_kg=[[2,.5],[.5,1]],stiffness_N_m=np.zeros((2,2)),damping_Ns_m=np.zeros((2,2)),
                   times_s=[0,1.5],force_N=[[0,0]],normals=np.eye(2),gaps_m=[1,2],
                   stops_N_m=[0,0],scan_s=.3,initial_m_s=[1,2],restitution=[.5,.5],
                   direction=dict(initial_m_s=[1,2]))
        data = solve(**job)
        a,b = data["events"]
        self.assertAlmostEqual(a["impulse_N_s"],4.5)
        self.assertAlmostEqual(b["delta_impulse_N_s"],3.75)
        self.assertAlmostEqual(a["loss_J"]+b["loss_J"],3.)
        np.testing.assert_allclose(data["samples"][0]["delta_m"],[-.75,-1.5])
        job["direction"]["initial_m_s"] = [1,0]
        with self.assertRaisesRegex(ValueError,"splits"):
            solve(**job)
