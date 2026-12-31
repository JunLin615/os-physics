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
        lower, upper = row["any_loaded_s"]
        self.assertLessEqual(lower,upper)
        self.assertLessEqual(upper,row["time_s"]+1e-15)
        for piece in row["pieces"]:
            audit = piece["result"]["steps"][0]["stops"]["closure_audit"]
            for key in ("compressed_windows_s","uncertain_windows_s"):
                self.assertTrue(all(0 <= a <= b <= piece["dt_s"] for a,b in audit[key]))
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

    def test_short_excursion_between_old_samples(self):
        from os_physics._pulse_closure import probe
        # Signed gap (u-c)^2-r^2. No original grid point is loaded.
        c, r = .53125, .0002
        controls = [c*c-r*r, c*c-c-r*r, (1-c)**2-r*r]
        path = [tilted(0.,0.,-d) for d in controls]
        self.assertTrue(np.all((np.linspace(0,1,17)-c)**2 > r*r))
        result = probe(path, np.array([0.,0.,1.]), 0., [0.,1.], 1e-8)
        self.assertLess(result["samples"], 120)
        self.assertEqual([s["loaded"] for s in result["switches"]],[True,False])
        for event, root in zip(result["switches"], [c-r,c+r]):
            a,b = event["bracket"]
            self.assertLessEqual(a, root)
            self.assertGreaterEqual(b, root)
            self.assertLessEqual(b-a, 1e-8)

    def test_moving_envelope(self):
        from os_physics._pulse_closure import _arc, _bound
        path = [tilted(s,x,z) for s,x,z in [(0.,.1,-.1),(.35,.2,.1),(.1,.1,.03)]]
        path[1][4,2] -= .15
        for a in np.arange(0,1,.125):
            lo,hi = _bound(_arc(path,a,a+.125), np.array([0.,0.,1.]), .01)
            for u in np.linspace(a,a+.125,11):
                x = (1-u)**2*path[0]+2*u*(1-u)*path[1]+u**2*path[2]
                n = np.array([[-(x[i+1,2]-x[i,2]),0.,1.] for i in (0,3)])
                total = (n / np.linalg.norm(n,axis=1)[:,None]).sum(axis=0)
                gap = (x[:3,None]-x[None,3:]) @ (total/np.linalg.norm(total))+.01
                self.assertTrue(np.all((lo <= gap) & (gap <= hi)))
