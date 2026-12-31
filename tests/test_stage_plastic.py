from copy import deepcopy
import json
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_track import case
from os_physics import solve
from os_physics.stage_tracks import Track


def plastic_case():
    job = case()
    motion = job["motion"]
    p = motion["thermal"]["brake_tracks"]["plate"]
    p.update(shape=[2,1,1],size_m=[.02,.02,.01],centre_m=[.01,.01],
             sigma_m=[.003,.003],friction_factor=1.,fraction=0.)
    p["elastic"] = dict(E_Pa=1e9,nu=.25,alpha_per_K=1e-5,normal_N=2.,shoe_N_m=2e6,
                        approach_m=2e-6,tangential_N_m=[1e6,1e6],coupled_mu=.1,
                        plastic=dict(yield_fraction=.5,viscosity_Ns_m=2.))
    motion["brake"]["kinetic_N"] = 0.
    return job


class StagePlastic(unittest.TestCase):
    def test_restart_and_heat(self):
        job = plastic_case()
        out = solve(job)["motion"]
        row = out["samples"][-1]
        track = row["brake_tracks"]["plate"]
        face = track["elastic"]
        self.assertGreater(face["plastic_J"],0.)
        self.assertAlmostEqual(track["stored_J"]+track["to_stage_J"],face["plastic_J"],places=18)
        self.assertLess(abs(row["thermal_imbalance_J"]),1e-18)
        self.assertLess(abs(out["imbalance_J"]),1e-13)
        self.assertTrue(np.all(np.array(face["cell_loss_J"])>0))
        self.assertGreater(face["plastic_m"][0][0][0],face["plastic_m"][1][0][0])
        part = deepcopy(job)
        part["travel_m"].pop()
        part["motion"]["times_s"].pop()
        part["motion"]["velocity_m_s"].pop()
        saved = solve(part)["motion"]["restart"]
        del part["motion"]["initial"]
        part["motion"].update(times_s=[1e-5,2e-5],restart=json.loads(json.dumps(saved)))
        self.assertEqual(solve(part)["motion"]["samples"][-1],row)

    def test_relax_and_reverse(self):
        # A single cell, no cross compliance, fixed normal force. At a
        # held distance the stress above yield decays exponentially.
        p = plastic_case()["motion"]["thermal"]["brake_tracks"]["plate"]
        p.update(shape=[1,1,1],to_stage_W_m2K=0.)
        p["elastic"].update(nu=0.,alpha_per_K=0.)
        track = Track(p,["legacy"],[],{})
        state = np.zeros(track.width)
        info = dict(legacy=dict(slip_m_s=0.,loss_W=0.))
        def response(y,x,approach=2e-6):
            return track.contact(y,np.array([approach]),np.array([x,0.]))
        force = response(state,0.)[-1]["elastic"]["normal_N"]
        cap = .1*force
        rate = 1/(1e-6+track.elastic.lateral[0,0])
        distance = .8*cap/rate
        def rhs(t,y):
            return track.rates(y,300.,info,data=response(y,distance))[0]
        end = solve_ivp(rhs,(0.,2/rate),state,rtol=1e-10,atol=1e-17).y[:,-1]
        actual = response(end,distance)[-1]["elastic"]
        expected = cap*(.5+.3/np.e)
        self.assertAlmostEqual(track.shear[0],expected,places=9)
        self.assertAlmostEqual(actual["plastic_J"],((.8*cap)**2-expected**2)/(2*rate),places=15)
        self.assertGreater(actual["plastic_m"][0][0][0],0.)
        # Unload, open and reverse. No flow in the unloaded dead band.
        unloaded = response(end,0.)[-1]["elastic"]
        self.assertLess(track.shear[0],0.)
        self.assertEqual(unloaded["plastic_W"],0.)
        self.assertEqual(response(end,-distance,-1e-6)[-1]["elastic"]["plastic_W"],0.)
        reverse = response(end,-2*distance)[-1]["elastic"]
        self.assertLess(reverse["plastic_m_s"][0][0][0],0.)
        self.assertAlmostEqual(reverse["plastic_W"],cap**2/4)
        self.assertAlmostEqual(track.shear[0],-cap)

    def test_invalid(self):
        job = plastic_case()
        job["motion"]["thermal"]["brake_tracks"]["plate"]["elastic"]["plastic"]["yield_fraction"] = 1.
        with self.assertRaisesRegex(ValueError,"yield_fraction"):
            solve(job)
