import unittest

import numpy as np
from scipy.linalg import block_diag

from benchmarks.shoe_partner_depth import body, spectral, study
from benchmarks.shoe_partner_square import motion
from benchmarks.shoe_partner_square_time import conductance
from benchmarks.shoe_partner_steps import advance


class Depth(unittest.TestCase):
    def test_independent_exponential(self):
        yz = motion(.002, "reset")[0]["yz_m"]
        s, a, left = body(yz, 4, True)
        p, b, right = body(yz, 3, False)
        self.assertAlmostEqual(s.sum(), 2.)
        self.assertAlmostEqual(p.sum(), .1)
        C, K = np.r_[s, p], block_diag(a, b)
        ids = np.r_[left, len(s)+right]
        sequence = [conductance(u) for u in (.001, .002, .0001)]
        gains = spectral(C, K, ids, sequence, .0003)
        old = np.zeros_like(C)
        total = predicted = 0.
        for i, g in enumerate(sequence):
            q = np.zeros_like(C)
            q[ids] = (i+np.arange(1, 9))*1e-5
            G = np.zeros_like(K)
            G[np.ix_(ids, ids)] = g
            old, mean = advance(C, K, G, q, .0003, old)
            total += .0003*(G @ mean)[:len(s)].sum()
            predicted += gains[i] @ q[ids]
        self.assertAlmostEqual(total, predicted, delta=1e-16)

    def test_replay_and_radius(self):
        a, b, _ = motion(.002, "reset")
        result = study({"still": [a, a, a], "move": [a, b, a]},
                       [(1, 0), (2, 0), (2, 2)], bins=1)
        base, shoe, both = result["cases"]["move"]["depths"]
        self.assertLess(base["max_gain_change"], 1e-14)
        self.assertLess(shoe["shared_radius_J"], shoe["allocation_radius_J"])
        self.assertAlmostEqual(both["from_previous_J"], both["shoe_out_J"]-shoe["shoe_out_J"])
        self.assertAlmostEqual(both["contrasts"]["still"]["change_J"], both["shoe_out_J"])
        for bad in ([], [(False, 0)], [(1, -1)]):
            with self.assertRaises(ValueError):
                study({"still": [a, a, a]}, bad, bins=1)
