import unittest

import numpy as np

from benchmarks.fixture_cuts import quadrature
from benchmarks.fixture_feedback import _cool, study
from benchmarks.fixture_flux import _brick, _tetra, D
from benchmarks.fixture_transfer import BATH, basis


class FixtureFeedback(unittest.TestCase):
    def test_uniform_robin(self):
        # Resistance in series: slab D/k plus uniform film 1/h.
        h = 3210.
        q = (300.1-BATH)/(D/100+1/h)
        counts = (10, 2, 2)
        base, area, _, _ = quadrature(-np.ones((5, 9)), "Q2", 1, 12)
        for method, mesh in (("P1", _tetra), ("Q2", _brick)):
            xyz, K = mesh(counts, 3)[:2]
            top = np.flatnonzero(xyz[:, 2] == D)
            H = basis(base, counts, method)
            delta = _cool(K, top, H, h*area)
            np.testing.assert_allclose(delta, .1-q*(D-xyz[:, 2])/100, atol=1e-13, rtol=0)

    def test_picard_and_condensed(self):
        row = study()
        state = row["history"][-1]
        self.assertLess(state["mismatch_K"], row["tolerance_K"])
        self.assertLess(abs(state["balance_W"]), 1e-10)
        # Condensed Q2 solution at the same gap and bath.
        self.assertAlmostEqual(state["tilt_nrad"], 18.551130, places=5)
        self.assertAlmostEqual(state["total_W"], .399950652, places=8)
        self.assertAlmostEqual(row["path"]["mean_stress_Pa"][2][2], -707.245, places=2)

    def test_incomplete(self):
        row = study(method="P1", max_steps=1)
        self.assertIn("unresolved", row)
        self.assertNotIn("path", row)
        state, = row["history"]
        self.assertGreater(state["extra_W"], 0.)
        self.assertAlmostEqual(state["balance_W"], -state["extra_W"])
        for kwargs in (dict(plane=0), dict(mechanical_layers=True), dict(tolerance_K=np.nan)):
            with self.assertRaises(ValueError):
                study(**kwargs)
