import json
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.shoe_partner_chronology import chord, contrasts, study


class Chronology(unittest.TestCase):
    def test_chord_at_interior(self):
        # y=t(1-t) reaches its largest permitted mean at the point t=.25.
        box = chord(np.array([[0.]]), np.array([[0.]]), np.array([2.]), (0., .25))
        self.assertEqual(box[0, 1], .1875)
        with self.assertRaises(ValueError):
            chord(None, None, None, (.8, .2))

    def test_paired_network(self):
        # Two heat capacities with switched conductance. A different energy
        # split at each impulse, but each split has total energy one.
        C = np.diag([2., 3.])
        K = np.zeros((2, 2))
        G = np.array([1., 2., .3, 3.])[:, None, None]*np.array([[1., -1.], [-1., 1.]])
        q = np.array([[.5, .5]]*4)
        bank = dict(C=C, K=K, ids=np.arange(2), contact=G, source=q, ns=1, dt=1.)
        times = [.5, .6]
        records = [(i, .2, .8, np.eye(2), times) for i in range(4)]
        weights = np.array([[1., -1.], [0., 1.]])
        coarse, raw = contrasts(bank, weights, records, 3)
        box, _ = contrasts(bank, weights, records, 3, panels=8)
        self.assertTrue(np.all(box[..., 0] >= coarse[..., 0]))
        self.assertTrue(np.all(box[..., 1] <= coarse[..., 1]))
        self.assertTrue(np.all(box[..., 0] >= raw[..., 0]))
        self.assertTrue(np.all(box[..., 1] <= raw[..., 1]))
        diff = np.zeros(2)
        for i, g in enumerate(G):
            A = -np.linalg.solve(C, g)
            augmented = np.zeros((3, 3))
            augmented[:2, :2] = A
            augmented[:2, 2] = -np.linalg.solve(C, q[i])
            diff = (expm(augmented) @ np.r_[diff, 1.])[:2]
            for t, energy in ((.2, [.45, 0.]), (.8, [0., .55])):
                diff += expm((1-t)*A) @ np.linalg.solve(C, energy)
            if i % 2:
                lo, hi = box[(i+1)//2].T
                self.assertTrue(np.all((lo <= weights@diff) & (weights@diff <= hi)))

    def test_material_labels(self):
        path = Path(__file__).parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(path.read_text())["corrected"]
        for r in rows:
            r["cell_means_K"] = [0.]*12
            r["platen"]["nu"] = .25
        result = study(rows, bins=2, allocation=2, depth=(1, 1), plane=1, panels=4,
                       plate_plane=1, strip_order=1, joint=True, contact_steps=2)
        self.assertLess(result["mass_gap_J"], 1e-16)
        self.assertGreater(result["pieces"], 0)
        self.assertEqual(result["norm_N"][0], [0., 0.])
        self.assertLess(result["norm_N"][-1][1], result["without_moment_N"][-1][1])

    def test_joint_correlation(self):
        # Constant mean location, but either node can be heated first.
        bank = dict(C=np.eye(2), K=np.diag([1., 2.]), ids=np.arange(2),
                    contact=np.zeros((1, 2, 2)), source=np.array([[.5, .5]]), ns=1, dt=1.)
        records = [(0, 0., 1., np.eye(2), [.5, .5], bank["source"])]
        control = []
        box, raw = contrasts(bank, np.eye(2), records, 2, 8, time_only=control)
        lo, hi = box[1].T
        baseline = .5*(-np.expm1([-1., -2.]))/[1., 2.]
        for t in (0., .25, .5, .75, 1.):
            change = .5*np.exp([t-1., -2*t])-baseline
            self.assertTrue(np.all((lo <= change) & (change <= hi)))
        self.assertTrue(np.all(hi-lo < np.diff(control[1], axis=1).ravel()))
        self.assertTrue(np.all(box[..., 0] <= box[..., 1]))

    def test_integer_substeps(self):
        from benchmarks.shoe_partner_chronology import substeps
        # Second motion leg, two energy bins per leg, three contact
        # intervals per bin and two allocation intervals per contact.
        pieces = [(2+i//6, i+.25, {"bin": i}) for i in range(12)]
        revised = substeps(pieces, 6, 3)
        self.assertEqual([r[0] for r in revised], np.repeat(np.arange(6, 12), 2).tolist())
        self.assertEqual([r[1:] for r in revised], [r[1:] for r in pieces])
        for n in (0, True, 4):
            with self.assertRaises(ValueError):
                substeps(pieces, 6, n)
