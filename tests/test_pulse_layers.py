"""Occluded contact, including a hidden pass through the upper envelope."""
import unittest

from os_physics import event_pulse
from test_pulse_shares import nested
from os_physics import solid_pulse
from os_physics._pulse_area import _front
from os_physics._stage_windows import audit
import numpy as np

def layered(mode="swept", offset=-1e-5):
    job = nested(mode,(0.,))
    job["stops"]["layers"] = "front"
    p = job["preload"]
    p["displacement_m"][12:16] = [[-2.,0.,offset]]*4
    p["effective_gap_m"][3:6] = [-.01-offset]*3
    p["pressure_Pa"][3:6] = [120.+12000*offset]*3
    del job["initial"]
    return job

def hidden():
    job = layered()
    job["structure"]["fixed"] = [i for i in range(48) if i != 38]
    job["initial"] = dict(velocity_m_s=[[0.,0.,0.] for _ in range(16)])
    job["initial"]["velocity_m_s"][12][2] = 1.
    segment, = job["segments"]
    segment["dt_s"]=1.e-4
    segment["loads_N"][12][2] = -20000.
    return job


class Layers(unittest.TestCase):
    def test_depth(self):
        for mode in ("swept", "area"):
            for height, targets, force in ((-.002,{0},60.),(.002,{1},72.),(0.,{0,1},60.)):
                job = layered(mode,height)
                step = solid_pulse.solve(**job)["steps"][0]
                stops = step["stops"]
                self.assertEqual(set(stops["target"]),targets)
                self.assertAlmostEqual(sum(stops["force_N"]),force)
                self.assertAlmostEqual(sum(stops["conductance_W_K"]),.5*force)
                self.assertAlmostEqual(stops["geometry"]["projected_m2"],.5)
                self.assertLess(abs(step["mechanical_residual_J"]),1e-12)
                self.assertLess(abs(step["thermal_residual_J"]),1e-12)
                # A permanently obscured layer must not trigger a subdivision.
                _, cut = audit(job,[step],1e-8,4)
                self.assertIsNone(cut)

    def test_affine(self):
        # Depths x, 1-x and 0.75 dominate respectively on x > .75,
        # x < .25 and the middle strip. Exact relative areas.
        depths = [np.array([0.,1.,0.]),np.array([1.,0.,1.]),np.full(3,.75)]
        for k, expected in enumerate([1/16,7/16,8/16]):
            area = sum(abs(np.linalg.det(cell[[0,i-1,i]]))/count
                       for cell,count in _front(np.eye(3),(0,1,2),depths,k)
                       for i in range(2,len(cell)))
            self.assertAlmostEqual(area,expected)

    def test_event(self):
        job = hidden()
        coarse = solid_pulse.solve(**job)["steps"][0]
        self.assertEqual(coarse["stops"]["changed"],[])
        segment, = job.pop("segments")
        segment.update(sweep_fraction=.5,sweep_curve="partners")
        initial = job.pop("initial")
        row, = event_pulse.solve(model=job,segments=[segment],initial=initial,max_step_s=1e-4,
                                 tolerance_s=1e-8,max_substeps=16)["steps"]
        first, last = row["events"]
        for event in (first,last):
            a,b = event["bracket_s"]
            self.assertLessEqual(b-a,1e-8)
        # Prior to first arrival, the second target has only the reference
        # preload bias. One free node, unit consistent mass and midpoint spring.
        a,b = first["bracket_s"]
        def displacement(t):
            return (t + .5*t*t*(-20000.+119.88/6))/(1+.25*t*t*1000.)
        self.assertLess(displacement(a),1e-5)
        self.assertGreater(displacement(b),1e-5)
        self.assertTrue(8e-5 < last["bracket_s"][0] < 9e-5)
        entry = row["pieces"][0]["result"]["steps"][0]["stops"]
        self.assertEqual(entry["entered_pairs"],[[0,0,1]])
        self.assertAlmostEqual(entry["sweep_trials"][0]["witness_s"],1.25e-5)
        self.assertLess(abs(row["thermal_residual_J"]),1e-10)
        self.assertLess(abs(row["mechanical_residual_J"]),1e-10)
