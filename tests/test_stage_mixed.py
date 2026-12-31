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
