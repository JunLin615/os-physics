import unittest

from benchmarks.feedback_solid_intersections import brackets, scan, release


class ReleasedSearch(unittest.TestCase):
    def test_exact_hits_and_failed_samples(self):
        rows = [dict(incident_W=v) for v in (1., 2., 3., 1., 3.)]
        rows[3] = dict(unresolved="failed")
        self.assertEqual(list(brackets(rows, 2.)), [(1, 1, 0.)])
        self.assertEqual(list(brackets(rows, 2.5)), [(1, 2, .5)])

    def test_independent_odd_starts(self):
        source = scan(4, 4, 3, (8., 9.))
        result = release(source, 3.1)["released"]
        self.assertEqual([r["skew_K"] for r in result["trials"]], [0., -.25, .25])
        self.assertEqual([r["candidate"] for r in result["trials"]], [0]*3)
        state, = result["candidates"]
        self.assertLess(state["odd_norm_K"], 1e-8)
        self.assertAlmostEqual(state["peak_K"], 308.246516, places=5)
        self.assertIn("unresolved", release(source, 4.)["released"])
