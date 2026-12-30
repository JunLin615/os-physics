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
            z, nominal, edge, rest, shifts, tail = material_box(rod, .5, e, 6, return_hull=True)
            s = 1j*np.pi
            for h, c in product((-1, -.4, 0., .25, 1), repeat=2):
                # Integrate the rod equation. The bead samples its whole mean.
                loss = .2*(1+h*e)+.3*s*(1+c*e)
                exact = .4/((.4+loss)*(.6+.1*s)-.16)
                self.assertLess(abs(exact-z[0]), edge[0]+rest[0])
                weights = [np.prod((1+np.array(sign)*[.2, c, h])/2)
                           for sign in product((-1, 1), repeat=3)]
                self.assertLess(abs(exact/z[0]-1-shifts[0]@weights), tail[0])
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

    def test_shared_corner_weights(self):
        # All channels see the same interpolated perturbation. Keeping
        # that column order matters even when component radii agree.
        import json
        from pathlib import Path
        from benchmarks.fin_clock_domain import Filter, relax
        from benchmarks.fin_clock_residual import integrate

        runs = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())["runs"]
        centre = np.array([.12, 20., 0.])
        half = np.zeros(3)
        filters, data, hulls = [], [], []
        for i, run in enumerate(runs):
            channels = [Filter(run, i, j, (2.+1j)*(1+j), integrator=integrate) for j in (1, 0)]
            filters.append(channels)
            vertices = np.outer([.01j, -.01j], [-1]*4+[1]*4)
            hulls.append((vertices, np.zeros(2)))
            values = [ch.evaluate(centre, half)[0]*(1+.6*v[-1]) for ch, v in zip(channels, vertices)]
            data.append(np.concatenate(values).real*1e-6)
        self.assertLess(relax(filters, data, centre, half, 0., hulls=hulls)[0], 1e-6)
        hulls[1] = -vertices, np.zeros(2)
        self.assertGreater(relax(filters, data, centre, half, 0., hulls=hulls)[0], 1.)

    def test_shared_material_search(self):
        result = compare(relative=1e-5, coherent=True)
        box = result["generated"]
        self.assertGreater(result["trial_upper_uK"], 1.)
        self.assertEqual(box["pending"], 0)
        self.assertGreater(box["smallest_excluded_lp_uK"], box["limit_uK"])
        volume = sum(np.prod(leaf["half_width"]) for leaf in box["leaves"])
        self.assertAlmostEqual(volume, np.prod(box["half_width"]))

    def test_variance_hull_with_audited_vertices(self):
        from fractions import Fraction as Q
        from unittest.mock import patch

        from benchmarks.fin_clock_material import FIELDS
        from benchmarks.fin_clock_space import audited_ports

        probe = dict(span_m=[0., .01], capacity_J_K=.1, contact_W_K=.4, lead_W_K=.2)
        rod = dict(length_m=.01, axial_W_m_K=.003, side_W_m_K=2.,
                   capacity_J_m_K=3., probes=[probe])
        e = 1e-4
        base = material_box(rod, .5, e, 8, sharp=True)
        with patch("benchmarks.fin_clock_space.audited_ports", wraps=audited_ports) as check:
            z, _, _, rest, shifts, tail = material_box(
                rod, .5, e, 8, sharp=True, return_hull=True, variance=True, audit_space=True)
        self.assertAlmostEqual(rest[0]/base[3][0], 1/3)
        signs = list(product((-1, 1), repeat=3))
        for call, sign in zip(check.call_args_list[1:], signs, strict=True):
            for k, direction in zip(FIELDS, sign):
                self.assertEqual(call.args[0][k], Q(rod[k])*(1+direction*Q(e)))
        for coords in product((-1., -.3, 0., .2, 1.), repeat=3):
            weights = [np.prod((1+np.array(v)*coords)/2) for v in signs]
            _, c, h = coords
            s = 1j*np.pi
            loss = .02*(1+h*e)+.03*s*(1+c*e)
            exact = .4/((.4+loss)*(.6+.1*s)-.16)
            self.assertLess(abs(exact/z[0]-1-shifts[0]@weights), tail[0])
        with self.assertRaises(ValueError):
            material_box(rod, .5, e, variance=1)
