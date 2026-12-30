import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.shoe_partner_local_history import contribution, study


class LocalHistory(unittest.TestCase):
    def test_oblique_response(self):
        rng = np.random.default_rng(57)
        z = -np.geomspace(.01, 300., 8)
        U = rng.normal(size=(8, 8))
        probe = rng.normal(size=(3, 8))
        shape = np.array([0, .1, .2, .7])
        centre = np.array([.25, .5, .25])
        width = np.array([.2, .2, .2])
        piece = dict(work_range_J_m2=[.01, .1], fraction=[.05, 1.], nodes=[0,1,2],
                     centre=centre, radius=width)
        low, high = contribution((z, U, probe), shape, piece).T
        for i in range(3):
            for sign in (-1, 1):
                bary = centre+sign*np.roll([.2, 0., -.2], i)
                initial = .5*(shape @ U[:4]+bary @ U[4:7])
                t = np.linspace(0., .95, 1025)
                for mass in (.01, .1):
                    sample = mass*(initial*np.exp(t[:, None]*z)) @ probe.T
                    self.assertTrue(np.all((low <= sample) & (sample <= high)))

    def test_energy_and_storage(self):
        source = Path(__file__).parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(source.read_text())["corrected"]
        r = study(rows, depth=2, order=1, divisions=2)
        self.assertGreater(r["strokes"], 0)
        for leg in r["history"]:
            self.assertGreater(leg["work_J"][0], 0)
            np.testing.assert_allclose(leg["storage_J"], leg["cumulative_J"], atol=1e-14, rtol=0.)

    def test_refined_crossing(self):
        from benchmarks.shoe_partner_local_history import substeps
        # At the interior contact cut the same impulse can go to either
        # substep. Two different gains expose accidental double counting.
        eye = np.eye(18)
        a = (np.zeros(18), eye, np.ones((1, 18)))
        b = (np.zeros(18), eye, np.full((1, 18), 3.))
        piece = dict(work_range_J_m2=[2., 2.], fraction=[.4, .6], nodes=[0, 1, 3],
                     centre=np.ones(3)/3, radius=np.ones(3))
        np.testing.assert_allclose(substeps([a, b], eye[0, :9], piece, 1, 2), [[2., 6.]])

    def test_refined_impulse(self):
        from scipy.linalg import block_diag, expm
        from benchmarks.shoe_partner_depth import body
        from benchmarks.shoe_partner_face import chart, split_contact
        from benchmarks.shoe_partner_local_history import responses
        source = Path(__file__).parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(source.read_text())["corrected"]
        bank = responses(rows, 1, 2, 2)
        yz = chart(rows, 2)[0][0]["yz_m"]
        A, B, left = body(yz, 1, True, True, 2)
        D, E, right = body(yz, 1, False, True, 2)
        C = block_diag(A, D)
        ids = np.r_[left, right+len(A)]
        contact = split_contact(rows, dict(dt=.0005, source=np.zeros(4)), 2, 2, 2)["contact"]
        # Propagate one joule at the centre of the platen in physical coordinates.
        T = np.linalg.solve(C, np.eye(len(C))[ids[13]])
        history = []
        for i, g in enumerate(contact):
            K = block_diag(B, E)
            K[np.ix_(ids, ids)] += g
            T = expm(-.00025*np.linalg.solve(C, K)) @ T
            if i % 2:
                for side in (ids[:9], ids[9:]):
                    corners = T[side[[0, 2, 6, 8]]]
                    history.extend([corners.mean(), corners @ [-.5, .5, -.5, .5]])
                history.append(1.)
        for run in (bank,responses(rows,1,2,2,conserved=True)):
            z, U, modal = run[0][0]
            np.testing.assert_allclose(modal @ (np.exp(z)*U[13]), history, atol=2e-10, rtol=1e-10)

    def test_matched_source(self):
        from benchmarks.shoe_partner_local_history import matched
        box = dict(work_range_J_m2=[1.,1.], fraction=[0.,1.], nodes=[0,1,2],
                   centre=np.ones(3)/3, radius=np.ones(3))
        weights = np.stack([np.r_[np.ones(4), np.zeros(4)],
                            np.r_[np.zeros(4), np.ones(4)]])
        state = (np.zeros(8), np.eye(8), weights)
        report = dict(inputs=dict(depth=[8,8], plane=3, plate_plane=3, bins=8,
                                  segment_pulses=True, consistent=True, contact_steps=4,
                                  cuts_m=[1e-5,2e-5,3e-5], strip_order=6),
                      history=[dict(force_N=[0]*5)])
        opts = matched(report)
        self.assertEqual(opts["contact_steps"], 16)
        for share in (0., .5, opts["share"], 1.):
            values = contribution(state, np.ones(4)/4, box, share=share)
            np.testing.assert_allclose(values, [[share]*2, [1-share]*2], atol=1e-15)
        report["inputs"]["plate_plane"] = 2
        with self.assertRaises(ValueError):
            matched(report)
