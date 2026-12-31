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


class SampledDisturbance(unittest.TestCase):
    def test_phase_and_delay(self):
        # Compare with the closed-form 2-state undamped oscillator.
        job = carriage()
        motion = job["motion"]
        motion["servos"]["x"]["trim_m"] = 0.
        period, lag = 1e-4, 3e-5
        w0 = np.sqrt(1e7)
        w = 2*np.pi*100.
        feedback = np.array([-6e6,-8000.])

        def transition(t):
            c, s = np.cos(w0*t),np.sin(w0*t)
            return np.array([[c,s/w0],[-w0*s,c]])

        def integral(t):
            return (np.eye(2)-transition(t))[:,0]/w0**2

        for delay, extra in [(0,0.),(1,lag),(3,0.),(0,lag)]:
            motion.update(controller=dict(period_s=period, delay_steps=delay, extra_delay_s=extra),
                          perturbation=dict(sampled_at_tick=True, drives=[
                              dict(frequency_Hz=100.,times_s=[0.,(1+delay)*period+extra],
                                   load_N_Nm=[[1.,0.,0.,0.,0.,0.]])]))
            out = solve(job)["motion"]
            drive = out["samples"][0]["perturbation"]["drives"][0]
            phase = np.exp(1j*w*period)
            H = phase*np.eye(2)-transition(period)
            # Harmonically forced particular solution minus its free evolution.
            forcing = H @ np.array([1.,1j*w])/(w0**2-w**2)
            old = transition(period-extra) @ integral(extra)
            new = integral(period-extra)
            closed = H-np.outer((old/phase+new)/phase**delay,feedback)
            x = np.linalg.solve(closed,forcing)
            np.testing.assert_allclose(amplitude(drive),x[0],rtol=1e-8,atol=0.)
            command = drive["held_real_N"][0]+1j*drive["held_imag_N"][0]
            np.testing.assert_allclose(command,feedback @ x/phase**(delay+bool(extra)),
                                       rtol=1e-8,atol=0.)
            # First nonzero request uses the open-loop state one tick after onset.
            point = drive["step"][1]
            self.assertAlmostEqual(point["held_N"][0],feedback @ integral(period),places=9)
            self.assertAlmostEqual(point["pose_m_rad"][0][0],integral(point["time_s"])[0],places=15)
            del motion["perturbation"]
            self.assertEqual(solve(job)["motion"]["restart"],out["restart"])

    def test_alias(self):
        job = heated()
        job["motion"].update(controller=dict(period_s=.01, delay_steps=0))
        job["motion"]["perturbation"]["sampled_at_tick"] = True
        with self.assertRaisesRegex(ValueError,"aliases"):
            solve(job)


class ClockPoles(unittest.TestCase):
    def test_growing_pair_and_delivery(self):
        job = carriage()
        m = job["motion"]
        m["servos"]["x"]["trim_m"] = 0.
        period, lag = .0004, .00015
        m["controller"] = dict(period_s=period,delay_steps=0,extra_delay_s=lag)
        drive = dict(frequency_Hz=100.,phase_s=[0.,lag/2,lag],base_m_s2=[1.,0.,0.])
        m["perturbation"] = dict(drives=[drive],poles=True,sampled_at_tick=True)
        report = solve(job)["motion"]["samples"][0]["perturbation"]
        item = report["drives"][0]
        first, mid, arrival = item["within_tick"]
        self.assertEqual(first["real"],item["real"])
        self.assertEqual(first["held_real_N"],mid["held_real_N"])
        w = 2*np.pi*100.
        old = first["held_real_N"][0]+1j*first["held_imag_N"][0]
        new = arrival["held_real_N"][0]+1j*arrival["held_imag_N"][0]
        self.assertAlmostEqual(new,old*np.exp(1j*w*period))
        # Free continuous motion until delivery, force = old - exp(i w t).
        w0 = np.sqrt(1e7)
        x = amplitude(item)
        v = amplitude(item,lambda r:r["velocity_m_rad_s"][0][0])
        part = -1/(1e7-w*w)
        for point in [mid,arrival]:
            t = point["phase_s"]
            c, s = np.cos(w0*t),np.sin(w0*t)
            expected = c*(x-part)+(v-1j*w*part)*s/w0+(1-c)*old/1e7+part*np.exp(1j*w*t)
            self.assertAlmostEqual(amplitude(point),expected,places=15)
        # Exact [x,v,old] period map for a unit mass with delayed PD.
        def free(t):
            c, s = np.cos(w0*t),np.sin(w0*t)
            return np.array([[c,s/w0],[-w0*s,c]])
        def load(t):
            return (np.eye(2)-free(t))[:,0]/1e7
        feedback = np.array([-6e6,-8000.])
        block = free(period)+np.outer(load(period-lag),feedback)
        matrix = np.vstack((np.column_stack((block,free(period-lag) @ load(lag))),
                            np.r_[feedback,0.]))
        radius = max(abs(np.linalg.eigvals(matrix)))
        self.assertGreater(radius,1.)
        self.assertAlmostEqual(report["poles"]["spectral_radius"],radius,places=8)

    def test_continuous(self):
        job = fixture()
        job["motion"]["perturbation"] = dict(poles=True)
        poles = solve(job)["motion"]["samples"][0]["perturbation"]["poles"]
        self.assertEqual(len(poles["real_per_s"]),12)
        self.assertAlmostEqual(poles["max_real_per_s"],-1.)


def release(period=.0004, lag=.00015):
    job = carriage()
    m = job["motion"]
    m["servos"]["x"]["trim_m"] = 0.
    m["controller"] = dict(period_s=period,delay_steps=0,extra_delay_s=lag)
    m["initial"] = dict(pose_m_rad=[[1e-9,0.,0.,0.,0.,0.]],velocity_m_rad_s=[[0.]*6])
    m["times_s"] = (np.arange(13)*period).tolist()
    m["velocity_m_s"] = job["travel_m"] = [[0.]]*13
    m["perturbation"] = dict(drives=[dict(times_s=m["times_s"],initial=m["initial"])],
                             sampled_at_tick=True,poles=True)
    return job


class ClockTrajectory(unittest.TestCase):
    def test_release(self):
        for period, lag in [(4e-4,1.5e-4),(5e-5,1.5e-5)]:
            job = release(period,lag)
            rows = solve(job)["motion"]["samples"]
            pert = rows[0]["perturbation"]
            if period > 1e-4:
                self.assertGreater(pert["poles"]["spectral_radius"],1.4)
                self.assertGreater(abs(rows[-1]["pose_m_rad"][0][0]),1e-8)
            else:
                # Other axes have undamped neutral modes.
                self.assertAlmostEqual(pert["poles"]["spectral_radius"],1.)
                self.assertLess(abs(rows[-1]["pose_m_rad"][0][0]),3e-10)
            for sample, estimate in zip(rows,pert["drives"][0]["step"]):
                self.assertFalse(sample["servos"]["x"]["saturated"])
                self.assertAlmostEqual(sample["pose_m_rad"][0][0],
                                       estimate["pose_m_rad"][0][0],places=15)
                self.assertAlmostEqual(sample["velocity_m_rad_s"][0][0],
                                       estimate["velocity_m_rad_s"][0][0],places=11)
                self.assertAlmostEqual(sample["servos"]["x"]["held_request_N"],
                                       estimate["held_N"][0],places=8)

    def test_locked(self):
        job = heated()
        job["motion"]["brake"] = dict(stage="X",point_m=[0.,0.,.015],static_N=3.,kinetic_N=1.)
        job["motion"]["perturbation"]["drives"][0]["initial"] = dict(
            velocity_m_rad_s=[[1e-5,0.,0.,0.,0.,0.]])
        with self.assertRaisesRegex(ValueError,"sticking"):
            solve(job)

    def test_queue_poles(self):
        job = release(.0001,.00003)
        m = job["motion"]
        m["controller"]["delay_steps"] = 2
        m["perturbation"] = dict(sampled_at_tick=True,poles=True)
        period, lag = .0001, .00003
        w = np.sqrt(1e7)
        def free(t):
            c,s = np.cos(w*t), np.sin(w*t)
            return np.array([[c,s/w],[-w*s,c]])
        def load(t):
            return (np.eye(2)-free(t))[:,0]/1e7
        # [x,v,old,command(t-2T),command(t-T)].
        block = np.zeros((5,5))
        block[:2,:2] = free(period)
        block[:2,2] = free(period-lag) @ load(lag)
        block[:2,3] = load(period-lag)
        block[2,3] = block[3,4] = 1.
        block[4,:2] = [-6e6,-8000.]
        expected = np.linalg.eigvals(block)
        for scale in [1.,.5]:
            m["perturbation"]["difference_scale"] = scale
            poles = solve(job)["motion"]["samples"][0]["perturbation"]["poles"]
            values = np.array(poles["real"])+1j*np.array(poles["imag"])
            for pole in expected:
                self.assertLess(min(abs(values-pole)),1e-8)
