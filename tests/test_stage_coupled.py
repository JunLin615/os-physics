import unittest

import numpy as np

from benchmarks.stage_track import case
from os_physics import solve
from os_physics._track_elastic import TrackElastic
from test_stage_spectrum import fixture


class CoupledStage(unittest.TestCase):
    def test_rotating_base(self):
        job = fixture()
        job["probes"]["edge"] = dict(stage="mount",point_m=[2.,0.,0.])
        job["motion"]["spectrum"]["drives"] = [
            dict(frequency_Hz=1.,angular_rad_s2=[0.,0.,1.],pivot_m=[-1.,0.,0.])]
        spec = solve(job)["motion"]["samples"][0]["spectrum"]
        drive = spec["harmonic"][0]
        omega = 2*np.pi
        translation = -2/(400-2*omega**2+4j*omega)
        rotation = -2/(800-2*omega**2+8j*omega)
        probe = drive["probes"]["edge"]
        observed = probe["absolute_real_m_s2"][1]+1j*probe["absolute_imag_m_s2"][1]
        self.assertAlmostEqual(observed,3-omega**2*(translation+2*rotation))
        self.assertAlmostEqual(drive["loss_W"],drive["input_W"])

    def test_thermal_preload(self):
        # nu=0, uniform temperature and face loading. Through thickness
        # expansion of a 1 cm slab drives a series spring.
        spec = dict(E_Pa=1e9,nu=0.,alpha_per_K=1e-5,normal_N=2.,shoe_N_m=2e6,
                    approach_m=2e-6,tangential_N_m=[1e6,2e6],coupled_mu=.1)
        block = TrackElastic(spec,(1,1,1),np.array([.02,.02,.01]))
        (weights,row),shear,rates = block.coupled(
            np.full((1,1,1),10.),np.ones(1),np.array([2e-6]),np.zeros(2))
        self.assertAlmostEqual(row["normal_N"],3e-6/(1/2e6+.01/(1e9*.02**2)))
        self.assertLess(np.linalg.norm(shear),1e-12)

    def test_capped_track(self):
        job = case()
        motion = job["motion"]
        motion["spectrum"] = {}
        p = motion["thermal"]["brake_tracks"]["plate"]
        p.update(shape=[2,1,1],size_m=[.02,.02,.01],centre_m=[.01,.01],
                 sigma_m=[.003,.003],friction_factor=1.,fraction=0.)
        p["elastic"] = dict(E_Pa=1e9,nu=.25,alpha_per_K=1e-5,normal_N=2.,shoe_N_m=2e6,
                            approach_m=2e-6,tangential_N_m=[1e6,2e6],coupled_mu=.1)
        motion["brake"]["kinetic_N"] = 0.
        out = solve(job)["motion"]
        before,_,end = [s["brake_tracks"]["plate"]["elastic"] for s in out["samples"]]
        self.assertGreater(abs(before["tangential_N"][0][0][0]),1e-4)
        self.assertEqual(end["capped"],[[True],[True]])
        self.assertAlmostEqual(end["tangential_generalized_N_Nm"][0][0],-.1*end["normal_N"])
        self.assertLess(abs(out["imbalance_J"]),1e-13)
        self.assertLess(end["residual_N"],1e-9)
