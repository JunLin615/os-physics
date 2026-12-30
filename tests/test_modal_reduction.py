from fractions import Fraction as Q
import unittest

import numpy as np

from os_physics.modal_gate_box import averages
from os_physics.modal_reduction import rank_bands, scan, signed_bands


class Reduction(unittest.TestCase):
    def test_cut_cluster_and_cancellation(self):
        # With nearly equal responses of opposite sign, removing the
        # third mode increases rather than decreases the error.
        square = [1, 1, 4, 9]
        args = (np.eye(4), np.diag(square), square, np.eye(4))
        f = [[0, 0, 1, 1]]*2
        rows = [[0, 0, 1, -1], [0, 0, 2, -2]]
        rest = ([0, 1], f, rows, f, rows, [0]*4, [[0, .25]])
        kwargs = dict(mass_per_s=0, stiffness_s=0)
        report = scan(*args, [3, 1, 2], *rest, **kwargs)
        self.assertEqual(list(report), [3, 1, 2])
        self.assertIn("unresolved", report[1])
        for c in (2, 3):
            ref = averages(square[c:], [0]*(4-c), np.array(rows)[:, c:], [0, 1],
                           np.array(f)[:, c:], [[0, .25]])
            self.assertEqual(report[c]["intervals_m"], ref)
        self.assertLess(report[2]["intervals_m"][0][0][1],
                        -report[3]["intervals_m"][0][0][1])
        with self.assertRaises(ValueError):
            scan(*args, [2, 2], *rest, **kwargs)

    def test_contrast_error(self):
        # The true omitted response has projection 1 and the supplied
        # frozen projection is zero. The absolute contrast allowance
        # must include both signed terms.
        f = [[0, 1]]*2
        out = scan(np.eye(2), np.diag([1, 4]), [1, 4], np.eye(2), [1],
                   [0, 1], f, [0, 1], f, [0, 0], [0, 0], [[0, .1], [.2, .3]],
                   mass_per_s=0, stiffness_s=0, contrasts=[[-1, 2]])[1]
        self.assertEqual(out["intervals_m"], [[(Q(-3, 2), Q(3, 2))]])

    def test_alternating_bands(self):
        k = [1, 2, 3, 4, 5]
        f = np.ones((2, 5))
        p = np.arange(1, 6)
        options = [(1, 2, 3), (2, 4), (1, 2, 3, 4)]
        boxes = scan(np.eye(5), np.diag(k), k, np.eye(5), options, [0, 1], f, p, f, p,
                     [0]*5, [[0, 1]], mass_per_s=0, stiffness_s=0)
        for key, omitted in zip(options, [[1, 3, 4], [2, 3], [1, 3]], strict=True):
            ref = averages(np.array(k)[omitted], [0]*len(omitted), p[omitted], [0, 1],
                           f[:, omitted], [[0, 1]])
            self.assertEqual(boxes[key]["intervals_m"], [ref])

    def test_band_scores(self):
        k = [1, 2, 3, 4, 5]
        f = np.ones((2, 5))
        p = [[1, 1, 30, 1, 1], [1, 1, 1, 1, 50]]
        self.assertEqual(rank_bands(k, f, p, keep=3, prefix=1, width=1), (1, 2, 3, 4))
        self.assertEqual(rank_bands(k, f, p, keep=3, prefix=1, width=2), (3,))
        with self.assertRaises(ValueError):
            rank_bands(k, f, p, keep=4, prefix=1, width=2)

    def test_signed_design(self):
        # Only the omitted pair +4, -4 also cancels the second row.
        design = signed_bands([[0, 4, 1, -4, -1], [0, -3, 1, 3, 1]],
                              keep=3, prefix=1, width=1, quantum=Q(1, 100))
        self.assertEqual(design["boundaries"], (1, 2, 3, 4))
        self.assertEqual(design["combinations"], 6)
        self.assertEqual(design["rounded_peak"], 0)
        self.assertEqual(design["allowance"], Q(1, 100))
        with self.assertRaises(ValueError):
            signed_bands([[0, 2**63, -2**63]], keep=2, prefix=1, width=1, quantum=1)

    def test_round_once_per_band(self):
        result = signed_bands([[0, Q(1, 3), Q(1, 3), Q(-1, 4), Q(-1, 4)]],
                              keep=1, prefix=1, width=2, quantum=1)
        self.assertEqual(result["boundaries"], (1,))
        self.assertEqual(result["rounded_peak"], 1)
        self.assertLessEqual(abs(Q(1, 6)-result["rounded_peak"]), result["allowance"])

    def test_second_choice_and_equal_scores(self):
        options = dict(keep=2, prefix=1, width=1, quantum=1)
        tie = signed_bands([[0, 3, -3]], **options)
        self.assertEqual(tie["second_peak"], tie["rounded_peak"])
        unique = signed_bands([[0, 2, -5]], **options)
        self.assertEqual(unique["second_peak"], 5)
        self.assertEqual(unique["rounded_peak"], 2)
        one = signed_bands([[0, 1]], keep=1, prefix=1, width=1, quantum=1)
        self.assertIsNone(one["second_peak"])

    def test_exchange_neighbourhood(self):
        from itertools import combinations
        rng = np.random.default_rng(751)
        terms = rng.integers(-17, 20, (6, 11))
        for swaps in range(5):
            scores = []
            for lost in combinations(range(1, 5), swaps):
                for gained in combinations(range(5, 11), swaps):
                    omitted = lost+tuple(i for i in range(5, 11) if i not in gained)
                    scores.append((max(abs(terms[:, omitted].sum(axis=1))), omitted))
            scores.sort()
            result = signed_bands(terms, keep=5, prefix=1, width=1, quantum=1, exchanges=swaps)
            self.assertEqual(len(scores), result["combinations"])
            self.assertEqual(scores[0][0], result["rounded_peak"])
            self.assertEqual(scores[1][0] if swaps else None, result["second_peak"])
            omitted = tuple(i for i in range(11) if sum(i >= b for b in result["boundaries"]) % 2)
            self.assertEqual(omitted, scores[0][1])
        with self.assertRaises(ValueError):
            signed_bands(terms, keep=5, prefix=1, width=1, quantum=1, exchanges=5)
