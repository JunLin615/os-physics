import unittest

import numpy as np

from os_physics import stage_continuous as stage


def seated(b=.5):
    return dict(mass_kg=[[2,b],[b,1]], stiffness_N_m=[[0,0],[0,0]], damping_Ns_m=[[0,0],[0,0]],
                force_N=[[3,2],[3,2],[-2,1]], normals=[[1,0],[0,1]], times_s=[0,.4,1.1,1.2],
                gaps_m=[0,1], initial_captured=[True,False], restitution=[0,0],
                direction=dict(mass_kg=[[0,1],[1,0]]), scan_s=.02, stops_N_m=[0,0])


def together():
    job = seated()
    job.update(gaps_m=[1,2],initial_captured=[False,False],initial_m_s=[.5,1.],
               force_N=[[3,2.5]]*3,direction=dict(initial_m_s=[.5,1.]))
    return job


class Contacts(unittest.TestCase):
    def test_preloaded(self):
        # q2=t² until 1 s, impulse from M [0,2], then q1=−.5(t−1.1)²
        result = stage.solve(**seated())
        event, release = result["events"]
        a,b,c = result["samples"]
        self.assertEqual(a["reaction_N"],[2,0])
        self.assertEqual(a["delta_reaction_N"],[-2,0])
        self.assertAlmostEqual(event["time_s"],1)
        self.assertAlmostEqual(event["impulse_N_s"],2)
        self.assertAlmostEqual(event["loss_J"],2)
        support, = event["support_impulses"]
        self.assertAlmostEqual(support["impulse_N_s"],1)
        self.assertAlmostEqual(support["delta_impulse_N_s"],2)
        self.assertEqual(b["captured"],[True,True])
        np.testing.assert_allclose(b["reaction_N"],[3,2])
        self.assertEqual(release["release"],"command")
        self.assertEqual(c["captured"],[False,True])
        np.testing.assert_allclose(c["q_m"],[-.005,1])
        np.testing.assert_allclose(c["reaction_N"],[0,1.5])
        np.testing.assert_allclose(c["delta_reaction_N"],[0,1])

    def test_separate(self):
        # b<0 prevents a compressive holding impulse. First coordinate
        # conserves momentum 2 v1 + b v2 during the second capture.
        result = stage.solve(**seated(-.5))
        release,event = result["events"][:2]
        self.assertEqual(release["release"],"impact")
        self.assertEqual(event["support_impulses"][0]["impulse_N_s"],0)
        self.assertAlmostEqual(event["impulse_N_s"],1.75)
        self.assertAlmostEqual(event["delta_impulse_N_s"],1.)
        self.assertAlmostEqual(event["loss_J"],1.75)
        held = result["samples"][1]
        self.assertEqual(held["captured"],[False,True])
        np.testing.assert_allclose(held["v_m_s"],[-.35,0],atol=1e-14)
        np.testing.assert_allclose(held["delta_m_s"],[1,0],atol=1e-14)

    def test_joint(self):
        data = stage.solve(**together())
        for j,event in enumerate(data["events"]):
            self.assertAlmostEqual(event["time_s"],1.)
            self.assertAlmostEqual(event["shift_s"],-1/3)
            self.assertAlmostEqual(event["impulse_N_s"],[4.5,3.75][j])
        np.testing.assert_allclose(data["samples"][-1]["reaction_N"],[3,2.5])

    def test_initial(self):
        with self.assertRaisesRegex(ValueError,"tangent"):
            stage.solve(**dict(seated(),direction=dict(initial_m_s=[1,0])))
        with self.assertRaisesRegex(ValueError,"indeterminate"):
            stage.solve(**dict(seated(),force_N=[[1,2]]*3))

    def test_split(self):
        job = dict(together(),direction=dict(initial_m_s=[1,0]))
        with self.assertRaisesRegex(ValueError,"splits"):
            stage.solve(**job)
        result = stage.branches(job,1e-4)
        for key,order in [("forward",[0,1]),("backward",[1,0])]:
            events = result[key]["replay"]["events"]
            self.assertEqual([r["stop"] for r in events],order)
            self.assertLess(events[0]["time_s"],events[1]["time_s"])
            np.testing.assert_allclose(result[key]["secants"][0]["q_m"],[.4,0],atol=1e-11)

    def test_uncoupled(self):
        job = dict(seated(0.),direction=dict(gaps_m=[0,1]))
        event = stage.solve(**job)["events"][0]
        self.assertEqual(event["support_impulses"][0]["impulse_N_s"],0)

    def test_smooth_release(self):
        # Two copies of a free relative oscillator with different frequencies.
        k = np.array([[1.,-1],[-1,1]])
        K = np.kron(np.diag([1.,4]),k)
        v = [1,-1,2,-2]
        job = dict(mass_kg=np.eye(4), stiffness_N_m=K, damping_Ns_m=np.zeros((4,4)),
                   times_s=[0,.28,.5,.8], force_N=np.zeros((3,4)),normals=np.eye(4)[::2],
                   gaps_m=[0,0],initial_m=[-.25,.75]*2,initial_m_s=v,restitution=[0,0],
                   stops_N_m=[0,0],direction=dict(initial_m_s=v,stiffness_N_m=2*K),scan_s=.01)
        data = stage.solve(**job)
        self.assertEqual([s["captured"] for s in data["samples"]],
                         [[True,True],[True,False],[False,False]])
        for e in data["events"]:
            self.assertAlmostEqual(e["shift_s"],-e["time_s"],12)
        replay = stage.branches(job,1e-5)
        for i,row in enumerate(data["samples"]):
            for key,delta in [("q_m","delta_m"),("v_m_s","delta_m_s"),("reaction_N","delta_reaction_N")]:
                mean = np.mean([replay[k]["secants"][i][key] for k in ("forward","backward")],axis=0)
                np.testing.assert_allclose(row[delta],mean,atol=1e-8)

    def test_mixed(self):
        job = dict(seated(), restitution=[0,.5])
        event = stage.solve(**job)["events"][0]
        self.assertAlmostEqual(event["outgoing_m_s"],-1)
        self.assertAlmostEqual(event["support_impulses"][0]["impulse_N_s"],1.5)
        self.assertAlmostEqual(event["loss_J"],1.5)

    def test_weak_branch(self):
        with self.assertRaisesRegex(ValueError,"indeterminate"):
            stage.solve(**seated(0.))
