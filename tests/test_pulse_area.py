import json
import unittest

import numpy as np

from os_physics import solid_pulse
from test_pulse_faces import blocks


def area_case(axis, force):
    job = blocks(axis, force)
    job.update(stops=dict(preload_faces=True, search="area"))
    return job


class AreaPulse(unittest.TestCase):
    def test_consistent_face(self):
        # Integral of N_1^2 = area/6, vs area/3 for old nodal rule.
        job = area_case(2, -4.)
        dt = job["segments"][0]["dt_s"]
        drive = dict(frequency_Hz=1., loads_N=blocks(2,1.)["segments"][0]["loads_N"])
        row = solid_pulse.solve(**job, harmonic=drive)["steps"][0]
        k = 500.+12000./12
        z = -4*dt**2/(2+k*dt**2/2)
        self.assertAlmostEqual(row["relative_m"][1][2], z)
        self.assertAlmostEqual(row["frequency_Hz"][0], np.sqrt(k)/(2*np.pi))
        self.assertAlmostEqual(row["harmonic"]["relative_real_m"][1][2], 1/(k-(2*np.pi)**2))
        n = np.array([0.,0.,1.])+np.array([-z,0.,1.])/np.hypot(z,1.)
        n /= np.linalg.norm(n)
        np.testing.assert_allclose(row["stops"]["geometry"]["normal"][0], n)
        self.assertLess(abs(row["mechanical_residual_J"]), 1e-14)

    def test_boundary_and_restart(self):
        for load in (10.,-10.):
            job = area_case(0, load)
            first = solid_pulse.solve(**job)
            row = first["steps"][0]
            x = row["relative_m"][1][0]
            geometry = row["stops"]["geometry"]
            self.assertAlmostEqual(geometry["projected_m2"], .5*(1+min(0.,x)))
            self.assertAlmostEqual(sum(row["stops"]["force_N"]), 120*geometry["projected_m2"])
            self.assertLess(abs(row["mechanical_residual_J"]), 1e-14)
            tail = solid_pulse.solve(**job, restart=json.loads(json.dumps(first["restart"])))
            job["segments"] *= 2
            full = solid_pulse.solve(**job)
            self.assertEqual(tail["steps"], full["steps"][1:])

    def test_incoming_area(self):
        # Translate the upper triangle by 1/4 at preload, then let its
        # right vertex retreat. The new overlap is NOT limited by old samples.
        job = area_case(0, -10.)
        p = job["preload"]
        p["displacement_m"] = [[.25,0.,0.]]*4+[[0.]*3]*4
        row = solid_pulse.solve(**job)["steps"][0]
        self.assertAlmostEqual(row["entry_stops"]["geometry"]["projected_m2"], .75**2/2)
        self.assertGreater(row["stops"]["geometry"]["entered_m2"], 0.)
        self.assertLess(abs(row["mechanical_residual_J"]),1e-13)

    def test_no_overlap(self):
        job = area_case(0,0.)
        job["preload"]["displacement_m"] = [[2.,0.,0.]]*4+[[0.]*3]*4
        for _ in range(2):
            result = solid_pulse.solve(**job)
            self.assertEqual(result["steps"][0]["stops"]["force_N"], [])
            job["restart"] = json.loads(json.dumps(result["restart"]))

    def test_core(self):
        job = area_case(2, 0.)
        tie = dict(a=[[4,6,7]], b=[[1,2,3]], stiffness_N_m=900., alpha_per_K=.002,
                   core_initial_K=302., capacity_J_K=2., conductance_W_K=3.)
        job["preload"].update(ties=[tie], shortening_m=[.005])
        job["preload"]["patches"][0]["slope_W_KN"] = 0.
        job.update(equilibrium=True, sparse_modes=1)
        first = solid_pulse.solve(**job)
        row = first["steps"][0]
        # Six unit bearing heat capacities, 2 J/K core. Backward difference.
        step = .04
        delta = 2/(1+step*12*(1/6+1/2))
        core = 302.-step*12*delta/2
        self.assertAlmostEqual(row["tie_cores"][0]["core_K"], core)
        self.assertAlmostEqual(row["core_stored_J"], 2*(core-302.))
        self.assertAlmostEqual(row["stops"]["axial"]["tension_N"][0],
                               900*(.005-.002*np.sqrt(5)/3*(core-300.)))
        self.assertLess(abs(row["thermal_residual_J"]),1e-12)
        for source in (first, row["equilibrium"]):
            tail = solid_pulse.solve(**job, restart=json.loads(json.dumps(source["restart"])))
            self.assertAlmostEqual(tail["steps"][0]["entry_stops"]["axial"]["cores"][0]["core_K"],core)

    def test_guide(self):
        job = area_case(1, 10.)
        tie = dict(a=[[4,6,7]], b=[[1,2,3]], stiffness_N_m=900.,
                   radial=dict(clearance_m=.0001, stiffness_N_m=9000.))
        job["preload"].update(ties=[tie], shortening_m=[0.])
        row = solid_pulse.solve(**job,equilibrium=True)["steps"][0]
        y = row["relative_m"][1][1]
        guide = row["stops"]["axial"]["guides"][0]
        self.assertGreater(y/3, .0001)
        self.assertAlmostEqual(guide["energy_J"], .5*9000.*(y/3-.0001)**2)
        self.assertLess(abs(row["mechanical_residual_J"]),1e-12)

    def test_damped_mass(self):
        # Exact underdamped 1 kg oscillator, k=2500 N/m and c=40 Ns/m.
        job = blocks(2, -4.)
        job.update(stops=dict(preload_faces=True), equilibrium=True,
                   links=[dict(nodes=[1],axis=[0.,0.,1.],damping_N_s_m=40.)])
        job["segments"] = [dict(job["segments"][0], dt_s=.002)]*200
        result = solid_pulse.solve(**job)
        w = np.sqrt(2500.-20**2)
        for row in result["steps"]:
            t = row["time_s"]
            exact = -.0016*(1-np.exp(-20*t)*(np.cos(w*t)+20/w*np.sin(w*t)))
            self.assertLess(abs(row["relative_m"][1][2]-exact),2e-6)
        audit = solid_pulse.settling(result,displacement_m=1e-5,speed_m_s=.001,dwell_s=.05)
        self.assertTrue(audit["confirmed"])
        self.assertGreater(audit["since_s"], .1)
        self.assertNotEqual(result["restart"], result["steps"][-1]["equilibrium"]["restart"])
