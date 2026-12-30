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

    def test_consistent_storage(self):
        yz = motion(.002, "reset")[0]["yz_m"]
        for side in (True, False):
            mass = body(yz, 3, side, True)[0]
            lumped = body(yz, 3, side)[0]
            np.testing.assert_allclose(mass.sum(axis=1), lumped)
            self.assertGreater(np.linalg.eigvalsh(mass)[0], 0.)
            # Integrated square of an affine y-gradient equals
            # one third of the integrated uniform heat capacity.
            y = np.repeat([0., 1., 0., 1.], 4)
            self.assertAlmostEqual(y @ mass @ y, mass.sum()/3)

    def test_capacity_interaction(self):
        rows = motion(.002, "reset")
        row = study({"still": [rows[0]]*3, "move": rows}, [(2, 2)], bins=1, capacities=True)
        depth = row["cases"]["move"]["depths"][0]
        effects = depth["capacity_changes"]
        delta = depth["contrasts"]["still"]["capacity_changes"]["both"]
        self.assertAlmostEqual(delta["path_difference_J"], effects["both"]["shoe_out_J"])
        self.assertAlmostEqual(delta["change_J"], effects["both"]["change_J"])
        interaction = effects["interaction"]
        self.assertAlmostEqual(interaction["change_J"], effects["both"]["change_J"]
                               -effects["shoe"]["change_J"]-effects["plate"]["change_J"],
                               delta=1e-17)
        self.assertLess(interaction["shared_radius_J"], effects["both"]["shared_radius_J"])
