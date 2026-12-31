from copy import deepcopy
import json
import unittest

import numpy as np

from benchmarks.stage_track import case
from os_physics import solve


def fixture():
    pads = {str(i): dict(point_m=[x,y,0], stiffness_N_m=[100.,100.,150.],
                         damping_Ns_m=[1.,1.,2.])
            for i, (x,y) in enumerate([(-1,-1),(-1,1),(1,-1),(1,1)])}
    mount = dict(name="mount", mass_kg=2., inertia_kg_m2=[2.]*3, centre_m=[0.]*3,pads=pads)
    return dict(kind="stage_stack",frame="bench",gravity_m_s2=[0.]*3,
                stages=[mount], travel_m=[[0.],[0.]], probes={},
                motion=dict(times_s=[0.,.1],velocity_m_s=[[0.],[0.]],max_step_s=.001,
                            spectrum=dict(drives=[dict(frequency_Hz=2.,base_m_s2=[1.,0.,0.])])))


class StageSpectrum(unittest.TestCase):
    def test_damped_block(self):
        job = fixture()
        job["motion"]["initial"] = dict(pose_m_rad=[[.001,0,0,0,0,0]],
                                        velocity_m_rad_s=[[0.]*6])
        row = solve(job)["motion"]["samples"][-1]
        # Mass 2 kg, k=400, c=4. Decay rate 1/s.
        w = np.sqrt(199.)
        x = .001*np.exp(-.1)*(np.cos(.1*w)+np.sin(.1*w)/w)
        self.assertAlmostEqual(row["pose_m_rad"][0][0], x, places=12)
        spec = row["spectrum"]
        np.testing.assert_allclose(spec["frequency_Hz"],np.sqrt([200,200,300,300,300,400])/(2*np.pi))
        h = spec["harmonic"][0]
        omega = 4*np.pi
        expected = -2/(400-2*omega**2+4j*omega)
        self.assertAlmostEqual(h["real_m_rad"][0][0]+1j*h["imag_m_rad"][0][0],expected)
        self.assertAlmostEqual(h["input_W"],2*abs(omega*expected)**2)
        self.assertAlmostEqual(h["input_W"],h["loss_W"])

    def test_beam_and_torsion(self):
        job = fixture()
        length = 2.
        beam = dict(root_m=[0.,0.,0.],tip_m=[0.,0.,length],EA_N=1e4,EI_Nm2=100.,GJ_Nm2=60.)
        tip = dict(name="tip", mass_kg=3., inertia_kg_m2=[1.]*3, centre_m=beam["tip_m"],
                   pads={},beam=beam)
        job["stages"].append(tip)
        job["travel_m"] = job["motion"]["velocity_m_s"] = [[0.,0.]]*2
        job["probes"]["end"] = dict(stage="tip",point_m=beam["tip_m"])
        job["motion"]["spectrum"]["drives"] = [
            dict(frequency_Hz=1e-6,real_N_Nm=[[0.]*6,[1.,0.,0.,0.,0.,0.]]),
            dict(frequency_Hz=1.,imag_N_Nm=[[0.]*6,[0.,0.,0.,0.,0.,1.]])]
        row = solve(job)["motion"]["samples"][-1]
        bend, twist = row["spectrum"]["harmonic"]
        # Base compliance, base rotation and relative Euler-Bernoulli deflection.
        self.assertAlmostEqual(bend["probes"]["end"]["real_m"][0],
                               1/400+length**2/600+length**3/300,places=12)
        # Two polar inertias with a 30 Nm/rad torsion spring in between.
        w = 2*np.pi
        a = 800+8j*w-2*w*w+30
        expected = 1j*a/(a*(30-w*w)-30**2)
        self.assertAlmostEqual(twist["real_m_rad"][1][5]+1j*twist["imag_m_rad"][1][5],expected)

    def test_compliant_track(self):
        job = case()
        motion = job["motion"]
        p = motion["thermal"]["brake_tracks"]["plate"]
        p.update(shape=[1,1,1],size_m=[.02,.02,.01],centre_m=[.01,.01],
                 friction_factor=1.,fraction=0.)
        p["elastic"] = dict(E_Pa=1e9, nu=0., alpha_per_K=0.,normal_N=2.,shoe_N_m=2e6,
                            approach_m=2e-6,tangential_N_m=[1e6,2e6])
        motion["brake"]["kinetic_N"] = 0.
        motion["spectrum"] = dict(drives=[dict(frequency_Hz=100.,base_m_s2=[1.,1.,1.])])
        full = solve(job)["motion"]
        row = full["samples"][-1]
        face = row["brake_tracks"]["plate"]["elastic"]
        self.assertLess(face["tangential_work_J"],0.)
        self.assertAlmostEqual(face["tangential_work_J"],-face["tangential_J"],places=14)
        self.assertLess(abs(full["imbalance_J"]),1e-14)
        # Independent condensed rate inferred from the actual port reaction.
        k = -face["tangential_N"][0][0][0]/row["pose_m_rad"][0][0]
        self.assertTrue(0 < k < 1e6)
        h = full["samples"][0]["spectrum"]["harmonic"][0]
        self.assertAlmostEqual(h["real_m_rad"][0][0],-1/(1e7+k-(200*np.pi)**2),places=14)
        half = deepcopy(job)
        half["travel_m"].pop()
        half["motion"]["times_s"].pop()
        half["motion"]["velocity_m_s"].pop()
        saved = solve(half)["motion"]["restart"]
        del half["motion"]["initial"]
        half["motion"].update(times_s=[1e-5,2e-5],restart=json.loads(json.dumps(saved)))
        self.assertEqual(solve(half)["motion"]["samples"][-1],row)

    def test_sticking_and_opening(self):
        job = case()
        motion = job["motion"]
        motion["initial"]["velocity_m_rad_s"] = [[0.]*6]
        motion["spectrum"] = dict(drives=[dict(frequency_Hz=100.,base_m_s2=[1.,0.,0.])])
        row = solve(job)["motion"]["samples"][0]
        spec = row["spectrum"]
        self.assertEqual(spec["held"], ["legacy"])
        self.assertEqual(len(spec["frequency_Hz"]),5)
        self.assertAlmostEqual(spec["harmonic"][0]["real_m_rad"][0][0],0.)
        motion["initial"]["pose_m_rad"][0][2] = 1e-5
        spec = solve(job)["motion"]["samples"][0]["spectrum"]
        self.assertEqual(len(spec["unresolved"]),3)
