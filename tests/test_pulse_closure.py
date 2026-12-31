import unittest

import numpy as np

from os_physics import event_pulse
from os_physics._pulse_closure import restrict
from test_pulse_bisector import tilted
from test_pulse_swept import turning


class Closure(unittest.TestCase):
    def test_open_ends_and_preload(self):
        # Full projection all along, z separation .06-.32*u*(1-u).
        path = [tilted(0., 0., -height) for height in (.06, -.10, .06)]
        patch = dict(faces=[[0,1,2]], other=[[3,4,5]], kn_Pa_m=100., preload_Pa=1.)
        for sign in [1., -1.]:
            rows = [dict(pair=[0,0,0], window=[0.,1.])]
            limit = restrict(rows, [patch], [np.array([0.,0.,sign])], path[0], path[2],
                             2*(path[2]-path[1]), 1e-7)
            self.assertAlmostEqual(limit,.5)
            changes = rows[0]["closure"]["switches"]
            self.assertEqual([x["loaded"] for x in changes], [sign>0,sign<0])
            for hit, exact in zip(changes,np.roots([.32,-.32,.06-sign*.01])[::-1]):
                a,b = hit["bracket"]
                self.assertLessEqual(a,exact)
                self.assertGreaterEqual(b,exact)
                self.assertLessEqual(b-a,1e-7)

    def test_full_path(self):
        job = turning()
        job["segments"][0]["sweep_curve"] = "closure"
        row = event_pulse.solve(**job)["steps"][0]
        self.assertEqual(row["event_count"],2)
        first = row["pieces"][0]
        self.assertEqual(first["remaining"]["sweep_curve"],"closure")
        trial = first["result"]["steps"][0]["stops"]["sweep_trials"][0]
        self.assertIn("closure",trial["candidates"][0])

    def test_normal_reversal(self):
        job = turning()
        model = job["model"]
        model["structure"]["fixed"] = [i for i in range(24) if i>=9 or i%3!=2]
        model["preload"]["displacement_m"] = [[0.,0.,0.]]*8
        job["initial"] = dict(relative_m=[[0.,0.,.07]]*3+[[0.]*3]*5,
                              velocity_m_s=[[0.,0.,-8.]]*3+[[0.]*3]*5)
        job["segments"][0].update(sweep_curve="closure", loads_N=[[0.,0.,800.]]*3+[[0.]*3]*5)
        row = event_pulse.solve(**job)["steps"][0]
        self.assertEqual(row["event_count"],2)
        trial = row["pieces"][0]["result"]["steps"][0]["stops"]["sweep_trials"][0]
        candidate, = trial["candidates"]
        self.assertEqual(candidate["window"],[0.,1.])
        report = candidate["closure"]
        self.assertFalse(report["first_loaded"])
        self.assertEqual([e["loaded"] for e in report["switches"]],[True,False])
