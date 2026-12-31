import unittest

import numpy as np

from os_physics._pulse_area import curve_candidates
from os_physics._pulse_closure import restrict
from test_pulse_bisector import tilted


class Partial(unittest.TestCase):
    def test_change_inside_overlap(self):
        a,b = tilted(0.,-.5,.1),tilted(0.,.5,.1)
        patch = dict(faces=[[0,1,2]], other=[[3,4,5]], kn_Pa_m=1.)
        rows,_ = curve_candidates([patch], a,b,b-a,1.,1e-7,moving=True)
        self.assertEqual(len(rows),1)
        self.assertTrue(any(abs(u-.5)<1e-10 for u in rows[0]["topology"]))

    def test_mixed(self):
        patch = dict(faces=[[0,1,2]], other=[[3,4,5]], kn_Pa_m=1.)
        a = tilted(0.,0.,.12)
        b = tilted(0.,0.,-.04)
        for x in (a,b):
            x[4,2] -= .10
        rows = [dict(pair=[0,0,0],window=[0.,1.])]
        limit = restrict(rows,[patch],[np.array([0.,0.,1.])],a,a,2*(a-b),1e-6)
        info = rows[0]["closure"]
        self.assertEqual(info["switches"],[])
        self.assertEqual([e["fully_loaded"] for e in info["partial_switches"]],[False,True])
        self.assertAlmostEqual(limit,.5,5)
