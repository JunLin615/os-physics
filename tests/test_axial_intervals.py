import json
from pathlib import Path
import unittest

import numpy as np
from os_physics import solve
from os_physics.axial_bank import Crosshead
from os_physics._axial_intervals import classify, _states


class Intervals(unittest.TestCase):
    def test_interior_pair(self):
        # One BDF-like polynomial with both endpoint gaps open.
        class Step:
            t = np.array([0.,1.])
            def sol(self, t):
                rise = (t-.25)*(.75-t)
                return np.array([rise,rise])
        head = Crosshead([0], [1.], 1., 1.)
        traces = [[]]
        classify(Step(), lambda y: np.array([max(0., y[0])/2]), traces, 1e-4,
                 head, np.array([0.]), 300., 1., np.array([0.]), 2)
        self.assertEqual([r["state"] for r in traces[0]],
                         ["open", "unresolved", "closed", "unresolved", "open"])
        for t, r in zip([.25,.75], traces[0][1::2]):
            self.assertLessEqual(r["start_s"], t)
            self.assertGreaterEqual(r["end_s"], t)
            self.assertLess(r["end_s"]-r["start_s"], .001)

    def test_failure_to_contract(self):
        status = _states(Crosshead([0],[1],1,1), np.array([300.]), np.array([1.]),
                         np.array([0.]), np.array([.1]), 300., 1., np.array([1.]))
        self.assertEqual(status.tolist(), [0])

    def test_switch(self):
        path = Path(__file__).resolve().parents[1]/"examples"/"axial_bank_cycle.json"
        data = json.loads(path.read_text())
        result = solve(dict(data, cells=4, event_resolution_s=.001, rtol=1e-6))
        first, middle, last = result["contact_intervals"]
        self.assertEqual([x["state"] for x in first], ["open","unresolved","closed","unresolved","open"])
        self.assertLess(middle[2]["start_s"], first[2]["end_s"])
        self.assertGreater(last[0]["end_s"], 7.)
        for trace in (first,middle,last):
            self.assertEqual(trace[0]["start_s"], 0.)
            self.assertEqual(trace[-1]["end_s"], 10.)
            for a,b in zip(trace, trace[1:]):
                self.assertEqual(a["end_s"],b["start_s"])
        with self.assertRaises(ValueError):
            solve(dict(data,event_resolution_s=0))
