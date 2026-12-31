import json
import unittest

import numpy as np

from os_physics import solid_pulse
from os_physics._pulse_area import _project, TRIANGLE_RULE
from test_pulse_area import area_case


def swept(axis, force):
    job = area_case(axis, force)
    job["stops"]["search"] = "swept"
    return job


class SweptPulse(unittest.TestCase):
    def test_half_span(self):
        # Unit traction only on x+y <= 1/2. Check force and first moments
        # independently of the projection code.
        tri = np.eye(3)[:,1:]
        n = np.array([0.,0.,1.])
        q = _project(tri, n, [(.5*tri, n, np.tile([1.,0.,0.],(3,1)))])
        self.assertAlmostEqual(q[:,0].sum()/6,1/8)
        np.testing.assert_allclose((TRIANGLE_RULE @ tri).T @ q[:,0]/6,[1/48]*2)
        # Transport from the xy plane to the yz plane.
        q = _project(tri,np.array([1.,0.,0.]),[(tri,n,np.tile([1.,0.,0.],(3,1)))])
        np.testing.assert_allclose(q,np.tile([0.,0.,-1.],(3,1)))

    def test_work_and_restart(self):
        job = swept(0,-10.)
        row = solid_pulse.solve(**job)
        s = row["steps"][0]
        self.assertGreater(s["stops"]["midpoint_iterations"],1)
        self.assertAlmostEqual(s["stops"]["interval_geometry"]["projected_m2"],
                               .5*(1.+s["relative_m"][1][0]/2))
        self.assertLess(abs(s["mechanical_residual_J"]),1e-13)
        self.assertGreater(s["slip_J"],0.)
        tail = solid_pulse.solve(**job,restart=json.loads(json.dumps(row["restart"])))
        job["segments"] *= 2
        self.assertEqual(tail["steps"],solid_pulse.solve(**job)["steps"][1:])

    def test_whole_crossing(self):
        # Kinematic stress test only. A triangle travels across an entire
        # seat between saves. Neither endpoint sees any common area.
        job = swept(0,0.)
        job["structure"]["fixed"] = [i for i in range(24) if i>=9 or i%3]
        job["preload"]["displacement_m"] = [[-1.2,0.,0.]]*4+[[0.]*3]*4
        job["initial"] = dict(velocity_m_s=[[60.,0.,0.]]*3+[[0.]*3]*5)
        job["structure"]["materials"][0]["E_Pa"] = 1.
        row = solid_pulse.solve(**job)["steps"][0]
        self.assertEqual(row["stops"]["transient_pairs"],[[0,0,0]])
        self.assertGreater(row["slip_J"],0.)
        segment = job.pop("segments")[0]
        event = solid_pulse.to_event(**job,segment=segment,tolerance_s=1e-6)
        a,b = event["bracket_s"]
        self.assertLess(a,.2/60)
        self.assertGreater(b,.2/60)
        self.assertLess(b-a,1e-6)

    def test_open(self):
        job = swept(2,45.)
        segment = job.pop("segments")[0]
        event = solid_pulse.to_event(**job,segment=segment,tolerance_s=1e-6)
        self.assertTrue(event["remaining"])
        self.assertIn("open",event["result"]["steps"][0]["stops"]["state"])


def fast_pass(fraction=.25):
    job = swept(0,0.)
    job["structure"]["fixed"] = [i for i in range(24) if i>=9 or i%3]
    job["preload"]["displacement_m"] = [[-1.2,0.,0.]]*4+[[0.]*3]*4
    job["structure"]["materials"][0]["E_Pa"] = 1.
    segments = job.pop("segments")
    segments[0]["sweep_fraction"] = fraction
    return dict(model=job,segments=segments,
                initial=dict(velocity_m_s=[[200.,0.,0.]]*3+[[0.]*3]*5),
                max_step_s=.04,tolerance_s=1e-6,max_substeps=200)


class SweepTravel(unittest.TestCase):
    def test_early_pass(self):
        from os_physics import event_pulse
        job = fast_pass()
        row = event_pulse.solve(**job)["steps"][0]
        self.assertAlmostEqual(row["time_s"], .04)
        self.assertEqual(row["event_count"],2)
        for event, exact in zip(row["events"], [.001,.011]):
            self.assertLess(abs(event["bracket_s"][1]-exact),1e-6)
        # Reference at constant speed: integral of .5*(1-|x|)^2
        # on [-1,1] times 12 Pa. Finite spring and slight deceleration.
        self.assertAlmostEqual(row["slip_J"],4.,delta=.02)
        self.assertAlmostEqual(sum(p["dt_s"] for p in row["pieces"]),.04)
        first = row["pieces"][0]["result"]["steps"][0]
        self.assertEqual(first["stops"]["sweep_trials"][0]["candidates"][0]["pair"],[0,0,0])
        for p in row["pieces"]:
            r = p["result"]["steps"][0]
            s = r["stops"]
            nodal = np.asarray(s["trace_impulse_N_s"])
            np.testing.assert_allclose(nodal.sum(axis=0),0.,atol=1e-15)
            np.testing.assert_allclose(s["trace_moment_N_m_s"],0.,atol=1e-13)
            self.assertAlmostEqual(nodal[:3,2].sum(),sum(s["normal_impulse_N_s"]))
        del job["segments"][0]["sweep_fraction"]
        self.assertEqual(event_pulse.solve(**job)["steps"][0]["event_count"],0)

    def test_controls(self):
        from os_physics import event_pulse
        for fraction in [0.,-1.,2.,True]:
            with self.assertRaisesRegex(ValueError,"sweep_fraction"):
                event_pulse.solve(**fast_pass(fraction))
        with self.assertRaisesRegex(ValueError,"max_substeps"):
            event_pulse.solve(**dict(fast_pass(),max_substeps=1))


def turning(speed=25., fraction=1.):
    job = fast_pass(fraction)
    # Unit tetra, consistent mass on the first three nodes contributes
    # 2 kg per row for common x velocity. Reverse in 40 ms.
    job["initial"]["velocity_m_s"] = [[speed,0.,0.]]*3+[[0.]*3]*5
    job["segments"][0].update(sweep_curve="quadratic", loads_N=[[-100*speed,0,0]]*3+[[0.]*3]*5)
    return job


def corner():
    job = fast_pass(1.)
    # Cross a narrow tip of the translational overlap hexagon.
    xyz = np.asarray(job["model"]["structure"]["nodes_m"],float)
    xyz[:,:2] = xyz[:,:2] @ np.array([[1.,-1.],[1.,1.]])/np.sqrt(2)
    job["model"]["structure"]["nodes_m"] = xyz.tolist()
    offset = [-.10,1.99/np.sqrt(2),0.]
    job["model"]["preload"]["displacement_m"] = [offset]*4+[[0.]*3]*4
    job["initial"]["velocity_m_s"] = [[8.,0.,0.]]*3+[[0.]*3]*5
    job["segments"][0].update(sweep_curve="quadratic")
    return job


class CurvedTravel(unittest.TestCase):
    def test_turn_and_corner(self):
        from os_physics import event_pulse
        for job, centre, half in [(turning(), .02, .02*np.sqrt(.2)),
                                  (corner(), .1/8., .01/np.sqrt(2)/8.)]:
            row = event_pulse.solve(**job)["steps"][0]
            self.assertEqual(row["event_count"],2)
            for event, exact in zip(row["events"], (centre-half,centre+half)):
                self.assertLess(abs(event["bracket_s"][1]-exact),1e-6)
            self.assertLess(abs(row["mechanical_residual_J"]),1e-10)
            self.assertGreater(row["slip_J"],0.)
            for p in row["pieces"][:-1]:
                self.assertEqual(p["remaining"]["sweep_curve"],"quadratic")
            del job["segments"][0]["sweep_curve"]
            self.assertEqual(event_pulse.solve(**job)["steps"][0]["event_count"],0)

    def test_exact_tangent_and_separation(self):
        from os_physics._pulse_area import _positive_windows
        self.assertEqual(_positive_windows(-1.,1.,-1.),[(.5,.5)])
        self.assertEqual(_positive_windows(1.,-1.,1.),[(0.,1.)])
        self.assertEqual(_positive_windows(-1.,0.,1.),[(.5,1.)])
        np.testing.assert_allclose(_positive_windows(3.,-5.,3.),[(0.,.25),(.75,1.)])

    def test_invalid_control(self):
        from os_physics import event_pulse
        job = turning()
        del job["segments"][0]["sweep_fraction"]
        with self.assertRaisesRegex(ValueError,"sweep_fraction"):
            event_pulse.solve(**job)
