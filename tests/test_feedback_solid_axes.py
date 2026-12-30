import unittest
from itertools import product

from benchmarks.feedback_solid_axes import contrasts, grid


class RefinementAxes(unittest.TestCase):
    def test_cross_term_and_partial_failure(self):
        runs = {}
        for i, j, k in product(range(2), repeat=3):
            t = [a/(4 << k) for a in range((4 << k)+1)]
            row = dict(times_s=t, midpoint_K=[300+x*(2*i-3*j+5*k-7*i*j*k) for x in t])
            runs[f"{i}{j}{k}"] = dict(blocks=1 << k, duration_s=1., paths=[row])
        d = contrasts(runs, 0)["contrasts"]
        self.assertEqual(len(d), 19)
        self.assertEqual(d["---"]["signed_peak_K"], -7)
        self.assertEqual(d["-11"]["signed_peak_K"], -5)
        self.assertEqual(len(d["-11"]["times_s"]), 9)
        runs["111"]["paths"][0]["times_s"][2] += .01
        self.assertIn("unresolved", contrasts(runs, 0)["contrasts"]["---"])
        runs["111"] = dict(unresolved="rejected")
        partial = contrasts(runs, 0)["contrasts"]
        self.assertEqual(partial["---"]["unresolved_runs"], ["111"])
        self.assertEqual(partial["0-0"]["signed_peak_K"], -3)

    def test_reflected_starts(self):
        data = grid(blocks=1, duration=1e-6, starts=())
        a, b = data["paths"]
        self.assertAlmostEqual(a["contrasts"]["---"]["signed_peak_K"],
                               b["contrasts"]["---"]["signed_peak_K"])
        self.assertIn("selection_unresolved", data["runs"]["111"]["paths"][0])
