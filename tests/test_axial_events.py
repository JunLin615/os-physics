import unittest

import numpy as np

from benchmarks.axial_events import events, speed
from benchmarks.axial_defect import BETA, H


class Events(unittest.TestCase):
    def test_two_active_others(self):
        # Independently differentiate all three reactions. Eliminating
        # target 0 from the full system gives its speed by Schur complement.
        F = np.array([0., 30., 50.])
        bath = np.array([290., 315., 320.])
        tip = np.array([310., 310., 312.])
        T = np.array([305., 307., 307.])
        matrix = H-np.diag(400*BETA*T)
        drive = .02*(4000+100*F)*(bath-np.exp(BETA*F)*tip)
        derivative = np.linalg.solve(matrix, drive)[0]
        exact = derivative/np.linalg.inv(matrix)[0, 0]
        for state in ("loaded", "uncertain"):
            a, b = speed(0, ["uncertain", state, state], np.array([F, F]), 0.,
                         bath, 0., tip, tip)
            self.assertLess(a, exact)
            self.assertGreater(b, exact)
            self.assertLess(b, 0.)

    def test_multiple_and_grazing(self):
        a, b = dict(state="open"), dict(state="loaded")
        pos = dict(state="uncertain", speed_nm_s=[1., 3.])
        neg = dict(state="uncertain", speed_nm_s=[-3., -1.])
        trace = [a, pos, b, neg, a, pos, a]
        r = events(trace)
        self.assertTrue(r["complete"])
        self.assertEqual([s["event"] for s in r["windows"]], ["entry", "release", "none"])
        for cut in (trace[:-1], [a, dict(pos, speed_nm_s=[0., 1.]), a], [a, neg, b], []):
            self.assertFalse(events(cut)["complete"])

    def test_continuum(self):
        from benchmarks.axial_continuum_bound import study
        r = study(128, limit=.05, match=True)
        left, centre, right = r["events_on_prefix"]
        self.assertEqual([w["event"] for w in left["windows"]], ["entry", "release"])
        self.assertEqual([w["event"] for w in right["windows"]], ["entry"])
        self.assertTrue(centre["complete"])
