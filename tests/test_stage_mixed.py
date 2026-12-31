import unittest
import numpy as np

from os_physics._pulse_closure import probe
from test_pulse_bisector import tilted


class MixedWindow(unittest.TestCase):
    def test_local_release(self):
        # Bisector projection coordinate x-t*z. The largest right
        # barycentric x weight is 2/3*(.8+t*h)/(1+.1*t). Its vertex
        # height contribution cancels the translation at the threshold.
        t = np.tan(.5*np.arctan(.1))
        threshold = .08*2/(3+.1*t)
        c, r = .531736, .00002
        path = []
        for value in (c*c, c*c-c, (1-c)**2):
            x = tilted(0.,.2, threshold+.01*(value-r*r))
            x[4,2] -= .1
            path.append(x)
        self.assertGreater(min(abs(np.linspace(0,1,257)-c)), r)
        data = probe(path, np.array([0.,0.,1.]), 0., [0.,1.], 1e-8)
        self.assertEqual(data["switches"], [])
        self.assertEqual([row["fully_loaded"] for row in data["partial_switches"]], [False,True])
        for hit, exact in zip(data["partial_switches"], (c-r,c+r)):
            left, right = hit["bracket"]
            self.assertLessEqual(left,exact)
            self.assertGreaterEqual(right,exact)
            self.assertLessEqual(right-left,1e-8)

    def test_pair_union(self):
        from os_physics._pulse_closure import coverage
        candidates = [dict(closure=dict(compressed_windows=[[.2,.4]],uncertain_windows=[[.4,.6]])),
                      dict(closure=dict(compressed_windows=[[.3,.5]],uncertain_windows=[[.5,.7]]))]
        report = coverage(candidates,2.)
        np.testing.assert_allclose(report["any_loaded_s"],[.6,1.])
        self.assertAlmostEqual(report["unresolved_pair_s"],.6)

    def test_analytic_duration(self):
        from os_physics._pulse_closure import coverage
        # Lower and upper lengths enclose the negative portion of (u-.5)^2-.01.
        path = [tilted(0.,0.,-d) for d in (.24,-.26,.24)]
        data = probe(path,np.array([0.,0.,1.]),0.,[0.,1.],1e-7)
        report = coverage([dict(closure=data)],2.)
        a,b = report["any_loaded_s"]
        self.assertLessEqual(a,.4)
        self.assertGreaterEqual(b,.4)
        self.assertLess(b-a,1e-6)
