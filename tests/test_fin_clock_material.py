from itertools import product
import unittest

import numpy as np

from benchmarks.fin_clock_material import compare, material_box


class FinMaterial(unittest.TestCase):
    def test_full_contact_analytic_interior(self):
        probe = dict(span_m=[0., .1], capacity_J_K=.1, contact_W_K=.4, lead_W_K=.2)
        rod = dict(length_m=.1, axial_W_m_K=.003, side_W_m_K=2.,
                   capacity_J_m_K=3., probes=[probe])
        for e in (0., .0001, .0002):
            z, nominal, edge, rest = material_box(rod, .5, e, 6)
            s = 1j*np.pi
            for h, c in product((-1, -.4, 0., .25, 1), repeat=2):
                # Integrate the rod equation. The bead samples its whole mean.
                loss = .2*(1+h*e)+.3*s*(1+c*e)
                exact = .4/((.4+loss)*(.6+.1*s)-.16)
                self.assertLess(abs(exact-z[0]), edge[0]+rest[0])
            if not e:
                self.assertEqual(edge[0], nominal[0])
                self.assertEqual(rest[0], 0.)
            else:
                self.assertGreater(edge[0], 100*nominal[0])
                self.assertGreater(rest[0], 0.)
        for bad in (-1, 1., np.nan):
            with self.assertRaises(ValueError):
                material_box(rod, .5, bad)

    def test_target_and_material_budget(self):
        result = compare(relative=1e-6)
        box = result["generated"]
        self.assertTrue(0. < result["target_allowance_uK"] < 1e-5)
        self.assertEqual(box["limit_uK"], 1.+result["target_allowance_uK"])
        self.assertAlmostEqual(result["trial_upper_uK"],
                               box["best"]["residual_uK"]+result["target_allowance_uK"])
        self.assertEqual(box["pending"], 0)
        self.assertGreater(box["smallest_excluded_lp_uK"], box["limit_uK"])
        for row in result["controls"]:
            self.assertEqual(len(row["target_uK"]), 12)
            self.assertTrue(.005 < max(row["fit_uK"]) < .02)
