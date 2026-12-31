"""Sliding boundaries within an unchanged set of selected partners."""
import unittest

import numpy as np

from os_physics import stage_reaction
from os_physics._stage_windows import _fraction_change, audit
from test_stage_area_memory import moving


def migrating():
    job = moving(period_s=1e-5)["job"]
    job.update(event_s=1e-8, partner_leaves=4, partner_fraction=3e-8)
    job["mount"]["preload"]["displacement_m"][1] = [.01,0.,0.]
    return job


class PartnerMotion(unittest.TestCase):
    def test_rotated_and_shared(self):
        # Left and right halves of equal area with disjoint interiors.
        a,b,c = np.eye(3)
        d = (a+b)/2
        left = [(np.array([a,d,c]),1)]
        right = [(np.array([c,b,d]),1)]
        self.assertAlmostEqual(_fraction_change(left,right),1.)
        self.assertAlmostEqual(_fraction_change(left+right,[(np.eye(3),2)]),.5)
        self.assertAlmostEqual(_fraction_change([(np.eye(3)[::-1],1)],left+right),0.)
        # Two corner triangles of area fraction 9/16 with common area 1/4.
        x = [(a+.75*(np.eye(3)-a),1)]
        y = [(b+.75*(np.eye(3)-b),1)]
        self.assertAlmostEqual(_fraction_change(x,y),5/8)

    def test_return(self):
        mount = migrating()["mount"]
        origin = np.zeros((10,3))
        speed = origin.copy()
        speed[1,0] = -.04
        same = dict(geometry=dict(patch=[0]*3, source=[0,0,1], target=[0,1,1],
                                  multiplicity=[1]*3),pressure_Pa=[120.]*3)
        step = dict(time_s=1.,relative_m=origin,projection_m=origin,velocity_m_s=speed,
                    stops=same,entry_stops=same)
        movement = []
        _, cut = audit(mount,[step],1e-6,4,movement=movement)
        self.assertIsNone(cut)
        peak, = movement
        self.assertAlmostEqual(peak["time_s"],.5)
        self.assertAlmostEqual(peak["fraction"],1/1.01-1/1.02)

    def test_refine(self):
        job = migrating()
        page = stage_reaction.coupled(**job,budget=1)
        row, = page["intervals"]
        self.assertIsNone(row["solid_bracket_s"])
        self.assertEqual(row["end_s"],5e-6)
        trial, = row["partner_probes"]
        self.assertTrue(trial["movement"]["over_limit"])
        for peak,step in zip(row["partner_movement"],page["pulse"]["steps"],strict=True):
            self.assertFalse(peak["over_limit"])
            self.assertFalse(step["stops"]["changed"])
        displacement = page["pulse"]["steps"][0]["relative_m"][1][0]
        self.assertAlmostEqual(row["partner_movement"][0]["fraction"],
                               1/1.01-1/(1.01+displacement),places=13)
        with self.assertRaisesRegex(ValueError,"mismatch"):
            stage_reaction.coupled(**dict(job,partner_fraction=.5),checkpoint=page["checkpoint"])

    def test_invalid(self):
        for limit in (0.,1.1,True,np.nan):
            with self.assertRaisesRegex(ValueError,"partner_fraction"):
                stage_reaction.coupled(**dict(migrating(),partner_fraction=limit))
