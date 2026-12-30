import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.guide_strip import _edge_residual, _spring, response
from benchmarks.stop_ritz import MODEL


class EdgeError(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_strip.json").read_text())

    def test_arbitrary_trace_residuals(self):
        # Compare the common majorant against multiple actual dual norms.
        p, g = 2, 5e13
        rng = np.random.default_rng(41)
        load = rng.normal(size=(32,18))
        slip = rng.normal(size=(32,9))*1e-9
        nominal = [-.4, .6]
        bound, _ = _edge_residual(p, MODEL, g, nominal, 0., [-.2,.5], [-.6,.7], load, slip)
        for span in ([-.2,.5], [-.6,.7], [-.5,.57], [-.25,.65]):
            c = response(p, MODEL, g, span, 0.)[:,1:]
            r = load.copy()
            r[:,9:] += slip @ (_spring(p, MODEL, g, span)-_spring(p, MODEL, g, nominal))
            self.assertTrue((np.sum((r @ c)*r, axis=1) <= bound).all())

    def test_rebalanced_edges(self):
        out = solve(dict(self.case, guide_edge_error_m=[0, .0001]))
        self.assertLess(out["offset_m"][1][1], 0.)
        self.assertGreater(out["detached_end_upper_m"], out["nominal_detached_end_upper_m"])
        for end in (.0049, .00495, .0051):
            example = solve(dict(self.case, guide_z_m=[0, end]))
            lo, hi = out["impulse_N_s"]
            self.assertLess(lo, example["impulse_N_s"][0])
            self.assertGreater(hi, example["impulse_N_s"][1])

    def test_zero_and_invalid(self):
        a = solve(self.case)
        b = solve(dict(self.case, guide_edge_error_m=[0.,0.]))
        self.assertEqual(a["offset_m"], b["offset_m"])
        for error in ([0., .005], [-1., 0.], [False, 0.], [0.]):
            with self.assertRaises(ValueError):
                solve(dict(self.case, guide_edge_error_m=error))
