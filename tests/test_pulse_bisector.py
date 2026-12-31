"""Projected geometry checks independent of the contact solver."""
import unittest

import numpy as np

from os_physics import event_pulse
from os_physics._pulse_area import curve_candidates
from test_pulse_swept import turning


def tilted(slope, offset, height):
    triangle = np.array([[0.,0.,0.],[1.,0.,slope],[0.,1.,0.]])
    return np.vstack([triangle,triangle+[offset,0.,height]])


def spans(start, control, end, moving=True):
    patch = dict(faces=[[0,1,2]], other=[[3,5,4]])
    entries, _ = curve_candidates([patch],start,end,2*(end-control),1.,1e-6,moving)
    return [row["window"] for row in entries]


class Bisector(unittest.TestCase):
    def test_hidden_window(self):
        a = tilted(0.,1.1,-1.)
        b = tilted(.4,1.1,-1.)
        # Orthogonal projection onto (1,0,s) gives overlap when
        # 1+s² > 1.1-s, with s=.2*(1-x²), x=2u-1.
        root = np.sqrt(1-5*(np.sqrt(.35)-.5))
        self.assertEqual(spans(a,b,a,False),[])
        np.testing.assert_allclose(spans(a,b,a), [[.5*(1-root),.5*(1+root)]],atol=1e-12,rtol=0.)

    def test_only_one_turning_face(self):
        from scipy.optimize import brentq
        a = tilted(0.,1.1,-1.)
        b = tilted(.4,1.1,-1.)
        b[3:] = a[3:]
        # The bisector tilts by half the angle of the first face.
        slope = brentq(lambda s: (1+s)*np.tan(.5*np.arctan(s))-.1, 0., .2)
        root = np.sqrt(1-5*slope)
        np.testing.assert_allclose(spans(a,b,a), [[.5*(1-root),.5*(1+root)]], atol=1e-11,rtol=0.)

    def test_four_roots(self):
        a = tilted(.2,1.01,0.)
        b = tilted(-.6,1.01,0.)
        # 1+s² > 1.01 with s=.2*(2*x²-1).
        l,r = .5*(1-np.sqrt(.75)), .25
        np.testing.assert_allclose(spans(a,b,a), [[0.,l],[r,1-r],[1-l,1.]],rtol=0.,atol=1e-12)

    def test_event_continuation(self):
        job = turning()
        job["segments"][0]["sweep_curve"] = "bisector"
        row = event_pulse.solve(**job)["steps"][0]
        self.assertEqual(row["event_count"],2)
        for e, t in zip(row["events"],.02*(1+np.array([-1,1])*np.sqrt(.2))):
            self.assertLess(abs(e["bracket_s"][1]-t),1e-6)
        self.assertEqual(row["pieces"][0]["remaining"]["sweep_curve"],"bisector")
