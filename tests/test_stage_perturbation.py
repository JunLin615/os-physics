import unittest
import numpy as np

from os_physics import solve
from test_stage_servo import carriage
from test_stage_plastic import plastic_case
from test_stage_spectrum import fixture


def heated():
    job = carriage()
    motion = job["motion"]
    motion.update(thermal=dict(initial_K=300.,capacity_J_K=.001,
                               baths=dict(room=dict(temperature_K=300.,conductance_W_K=1.))))
    motion["servos"]["x"].update(trim_m=0.,encoder_m_K=1e-6)
    motion["perturbation"] = dict(drives=[
        dict(frequency_Hz=100.,times_s=[0.,.00025,.001],base_m_s2=[1.,0.,0.]),
        dict(frequency_Hz=100.,times_s=[.001],stage_W=1.)])
    return job


def amplitude(record, field=lambda part: part["pose_m_rad"][0][0]):
    return field(record["real"])+1j*field(record["imag"])


class CoupledDisturbance(unittest.TestCase):
    def test_encoder_and_critical_damping(self):
        job = heated()
        result = solve(job)["motion"]
        base, power = result["samples"][0]["perturbation"]["drives"]
        w = 200*np.pi
        compliance = 1/(16e6-w**2+8000j*w)
        self.assertAlmostEqual(amplitude(base),-compliance,places=16)
        for row in base["step"]:
            u = 4000*row["time_s"]
            self.assertAlmostEqual(row["pose_m_rad"][0][0],
                                   -(1-(1+u)*np.exp(-u))/16e6,places=16)
        temperature = 1/(1+.001j*w)
        self.assertAlmostEqual(amplitude(power,lambda r:r["temperature_K"]),temperature)
        self.assertAlmostEqual(amplitude(power),-6*temperature*compliance,places=16)
        self.assertAlmostEqual(power["step"][0]["temperature_K"],1-1/np.e)
        del job["motion"]["perturbation"]
        self.assertEqual(solve(job)["motion"]["restart"],result["restart"])

    def test_plastic_port(self):
        job = plastic_case()
        motion = job["motion"]
        track = motion["thermal"]["brake_tracks"]["plate"]
        track.update(shape=[1,1,1],to_stage_W_m2K=0.)
        track["elastic"].update(nu=0.,alpha_per_K=0.)
        motion["initial"]["pose_m_rad"][0][0] = 2e-7
        motion["perturbation"] = dict(drives=[dict(frequency_Hz=8e4,base_m_s2=[1.,0.,0.])])
        result = solve(job)["motion"]
        record = result["samples"][0]["perturbation"]["drives"][0]
        # One sliding cell between yield and the friction cap.
        # Shoe and backing in series, eta p_dot = k(x-p)-Y.
        w = 2*np.pi*8e4
        k = 1/(1/1e6+1/15e6)
        ratio = k/(2j*w+k)
        x = -1/(1e7-w**2+k*(1-ratio))
        p = amplitude(record,lambda r:r["brake_tracks"]["plate"]["plastic_m"][0][0][0])
        np.testing.assert_allclose([amplitude(record),p],[x,x*ratio],rtol=1e-6,atol=0.)
        del motion["perturbation"]
        self.assertEqual(solve(job)["motion"]["restart"],result["restart"])

    def test_track_heat(self):
        job = plastic_case()
        motion = job["motion"]
        track = motion["thermal"]["brake_tracks"]["plate"]
        track.update(shape=[1,1,1],to_stage_W_m2K=1000.)
        track["elastic"].update(alpha_per_K=0.)
        motion["perturbation"] = dict(drives=[dict(frequency_Hz=1., stage_W=1.)])
        record = solve(job)["motion"]["samples"][0]["perturbation"]["drives"][0]
        # Two capacities, link g = area * film coefficient.
        s = 2j*np.pi
        ratio = .4/(.4+8*s)
        stage = 1/(.001*s+.4*(1-ratio))
        self.assertAlmostEqual(amplitude(record,lambda r:r["temperature_K"]),stage)
        self.assertAlmostEqual(amplitude(record,lambda r:r["brake_tracks"]["plate"]
                                         ["temperature_K"][0][0][0]),stage*ratio)

    def test_open_loop_and_validation(self):
        job = fixture()
        motion = job["motion"]
        motion["perturbation"] = motion["spectrum"]
        row = solve(job)["motion"]["samples"][0]
        self.assertAlmostEqual(amplitude(row["perturbation"]["drives"][0]).real,
                               row["spectrum"]["harmonic"][0]["real_m_rad"][0][0])
        motion["perturbation"]["difference_scale"] = 0.
        with self.assertRaisesRegex(ValueError,"difference_scale"):
            solve(job)
        job = heated()
        job["motion"]["controller"] = dict(period_s=.0001,delay_steps=1)
        with self.assertRaisesRegex(ValueError,"continuous servos"):
            solve(job)
