import unittest

import numpy as np
from scipy.linalg import block_diag

from benchmarks.shoe_partner_depth import body, spectral
from benchmarks.shoe_partner_face import average_bins, study, time_changes
from benchmarks.shoe_partner_square import motion
from benchmarks.shoe_partner_square_time import conductance
from benchmarks.shoe_partner_steps import advance


class HeatBins(unittest.TestCase):
    def test_four_independent_clocks(self):
        yz = motion(.002, "reset")[0]["yz_m"]
        s, a, left = body(yz, 3, True)
        p, b, right = body(yz, 2, False)
        C, K = np.r_[s, p], block_diag(a, b)
        ids = np.r_[left, len(s)+right]
        dt = .0002
        g = [conductance(u) for u in (.0001, .002, .001, .0003, .0015, 0.)]
        q = np.random.default_rng(78).uniform(0., 1e-5, size=(6, 8))
        held = average_bins(g, 3)
        power = average_bins(q, 3)

        def forward(matrices, loads, step):
            old = np.zeros_like(C)
            total = 0.
            for h, heat in zip(matrices, loads, strict=True):
                A = np.zeros_like(K)
                A[np.ix_(ids, ids)] = h
                Q = np.zeros_like(C)
                Q[ids] = heat
                old, mean = advance(C, K, A, Q, step, old)
                total += step*(A @ mean)[:len(s)].sum()
            return total

        base = forward(held[::3], 3*power[::3], 3*dt)
        source = forward(held, q, dt)
        contact = forward(g, power, dt)
        both = forward(g, q, dt)
        effects = time_changes(3, spectral(C, K, ids, held, dt), spectral(C, K, ids, g, dt))
        for key, expected in dict(time_total=both-base, time_power=source-base,
                                  time_contact=contact-base,
                                  time_interaction=both-source-contact+base).items():
            self.assertAlmostEqual(float((effects[key]*q).sum()), expected, delta=1e-17)

    def test_repeated_motion_leg(self):
        rows = motion(.002, "reset")
        paths = {"cycle": rows}
        with self.assertRaises(ValueError):
            study(paths, bins=4, time_group=3)
        with self.assertRaises(ValueError):
            study({"split": rows+rows[1:]}, bins=2, time_group=2)
        result = study(paths, bins=2, time_group=2, piece_bounds=True, mixed=True)
        e = result["cases"]["cycle"]["effects"]
        self.assertIn("interaction", e)
        self.assertAlmostEqual(e["time_total"]["value_J"],
                               sum(e[k]["value_J"] for k in
                                   ("time_power", "time_contact", "time_interaction")), delta=1e-16)
        for k in ("time_power", "time_contact", "time_interaction"):
            self.assertLessEqual(e[k]["piece_J"][0], e[k]["value_J"]+1e-16)
            self.assertLessEqual(e[k]["value_J"], e[k]["piece_J"][1]+1e-16)

    def test_direct_quadrature(self):
        paths = {"cycle": motion(.002, "reset")}
        settings = dict(plane=2, plate_plane=2, order=1, consistent=True)
        coarse = study(paths, bins=1, allocation=2, **settings)["cases"]["cycle"]
        fine = study(paths, bins=2, time_group=2, **settings)["cases"]["cycle"]
        effects = fine["effects"]
        direct = effects["time_direct_total"]["value_J"]
        self.assertAlmostEqual(fine["refined_J"]-coarse["refined_J"], direct, delta=1e-15)
        gap = effects["time_grouped_minus_direct"]["value_J"]
        self.assertGreater(fine["contact_gap_W_K"], 1e-6)
        self.assertGreater(abs(gap), 1e-10)
        self.assertAlmostEqual(direct, gap+effects["time_total"]["value_J"], delta=1e-16)
